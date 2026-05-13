import pysam
import bisect
from collections import defaultdict
import concurrent.futures
import os
from tqdm import tqdm
import pyBigWig
import pandas as pd
import pyfaidx
import os
import glob
from reporterNet.utils.paths import DATA_DIR
from reporterNet.utils.paths import REF_DIR
from reporterNet.utils.paths import OUTPUT_DIR
import pysam

from collections import defaultdict
def read_pair_generator(bam, chrom, start, end):
    """
    Generate read pairs in a BAM file within a specific genomic region.
    Using chrom, start, end directly is better for BED files (0-based half-open)
    than passing a region string (which is 1-based closed).
    """
    read_dict = defaultdict(lambda: [None, None])
    for read in bam.fetch(contig=chrom, start=start, stop=end):
        if not read.is_proper_pair or read.is_secondary or read.is_supplementary:
            continue
            
        qname = read.query_name
        if qname not in read_dict:
            if read.is_read1:
                read_dict[qname][0] = read
            else:
                read_dict[qname][1] = read
        else:
            if read.is_read1:
                yield read, read_dict[qname][1]
            else:
                yield read_dict[qname][0], read
            del read_dict[qname]

peak = str(DATA_DIR)+"/atac/k562/peaks.all_input_regions.ENCSR868FGK.bed"
peak = pd.read_csv(peak,sep="\t",header=None)

summits_by_chrom = defaultdict(list)
for row in peak.itertuples(index=False):
    chrom = str(row[0])
    peak_start = int(row[1])
    summit_offset = int(row[-1])
    summits_by_chrom[chrom].append(peak_start + summit_offset)

for chrom in summits_by_chrom:
    summits_by_chrom[chrom].sort()

fetch_regions = defaultdict(list)
for chrom, summits in summits_by_chrom.items():
    if not summits: continue
    curr_start = summits[0] - 1000
    curr_end = summits[0] + 1000
    for s in summits[1:]:
        s_start, s_end = s - 1000, s + 1000
        if s_start <= curr_end:
            curr_end = max(curr_end, s_end)
        else:
            fetch_regions[chrom].append((curr_start, curr_end))
            curr_start, curr_end = s_start, s_end
    fetch_regions[chrom].append((curr_start, curr_end))

def find_nearest_summit(center, summits):
    pos = bisect.bisect_left(summits, center)
    if pos == 0: return summits[0]
    if pos == len(summits): return summits[-1]
    before, after = summits[pos - 1], summits[pos]
    return after if (after - center) < (center - before) else before

def process_chromosome(args):
    """Processes a single chromosome. Must open its own BAM file."""
    chrom, regions, chrom_summits, bam_path = args
    
    bam_file = pysam.AlignmentFile(bam_path, "rb")
    processed_reads = set()
    
    chrom_results = []
    
    for start, end in regions:
        for read1, read2 in read_pair_generator(bam_file, chrom, start, end):
            
            qname = read1.query_name
            if qname in processed_reads:
                continue
            processed_reads.add(qname)
            
            r1_start, r2_start = read1.reference_start, read2.reference_start
            r1_end, r2_end = read1.reference_end, read2.reference_end
            assert r1_start < r1_end and r2_start < r2_end, f"Read {qname} has invalid coordinates: {r1_start}-{r1_end}, {r2_start}-{r2_end}"
            frag_start = r1_start if r1_start < r2_start else r2_start
            frag_end = r1_end if r1_end > r2_end else r2_end
            frag_center = (frag_start + frag_end) / 2.0
            
            nearest_summit = find_nearest_summit(frag_center, chrom_summits)
            
            chrom_results.append((
                chrom, 
                nearest_summit, 
                frag_start, 
                frag_end, 
                frag_end - frag_start, 
                frag_center, 
                frag_center - nearest_summit
            ))

    bam_file.close()
    return chrom_results

if __name__ == '__main__':
    bam_path_str = str(DATA_DIR) + "/atac_starr/dna/ENCFF196TXI.coordinate_sorted.dedup.bam"
    
    tasks = []
    for chrom, regions in fetch_regions.items():
        tasks.append((chrom, regions, summits_by_chrom[chrom], bam_path_str))
    
    all_results = []
    
    # Use ProcessPoolExecutor to use multiple CPU cores
    # max_workers defaults to the number of processors on the machine
    with concurrent.futures.ProcessPoolExecutor() as executor:
        for result in tqdm(executor.map(process_chromosome, tasks), total=len(tasks), desc="Processing Chromosomes"):
            all_results.extend(result)
            
    columns = ['chrom', 'nearest_summit', 'frag_start', 'frag_end', 'frag_length', 'frag_center', 'distance_to_summit']
    results_df = pd.DataFrame(all_results, columns=columns)

    output_filename = "fragment_distances_results.tsv"
    results_df.to_csv(output_filename, sep="\t", index=False)
    
    print(f"Success! Saved {len(results_df)} records to {output_filename}")