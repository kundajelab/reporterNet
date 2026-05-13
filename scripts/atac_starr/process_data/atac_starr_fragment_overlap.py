import pandas as pd
import pysam
from collections import defaultdict
import concurrent.futures
from tqdm import tqdm
from reporterNet.utils.paths import DATA_DIR

def read_pair_generator(bam, chrom, start, end):
    """
    Generate read pairs in a BAM file within a specific genomic region.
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


def process_chromosome(args):
    """
    Processes a single chromosome.
    """
    chrom, summits, bam_path = args
    bam_file = pysam.AlignmentFile(bam_path, "rb")
    
    chrom_total = set()
    chrom_overlap = set()
    chrom_fully_cover = set()
    
    for summit in summits:
        window_start = max(0, summit - 100)
        window_end = summit + 100
        
        for read1, read2 in read_pair_generator(bam_file, chrom, window_start, window_end):
            
            frag_id = read1.query_name
            
            # If we already calculated this fragment from a nearby peak, skip it
            if frag_id in chrom_total:
                continue
                
            assert read1.reference_start <= read1.reference_end, f"Read1 has invalid coordinates: {read1.reference_start} > {read1.reference_end}"
            assert read2.reference_start <= read2.reference_end, f"Read2 has invalid coordinates: {read2.reference_start} > {read2.reference_end}"

            frag_start = min(read1.reference_start, read2.reference_start)
            frag_end = max(read1.reference_end, read2.reference_end)
            
            chrom_total.add(frag_id)
            
            overlaps_window = (frag_start <= window_end) and (frag_end >= window_start)
            fully_covers_window = (frag_start <= window_start) and (frag_end >= window_end)
            
            if overlaps_window:
                chrom_overlap.add(frag_id)
            if fully_covers_window:
                chrom_fully_cover.add(frag_id)

    bam_file.close()
    
    return len(chrom_total), len(chrom_overlap), len(chrom_fully_cover)


if __name__ == '__main__':
    
    bam_path_str = str(DATA_DIR) + "/atac_starr/dna/ENCFF196TXI.coordinate_sorted.dedup.bam"
    peak_path = str(DATA_DIR) + "/atac/k562/peaks.all_input_regions.ENCSR868FGK.bed"

    peak = pd.read_csv(peak_path, sep="\t", header=None)
    
    print("Grouping summits by chromosome...")
    summits_by_chrom = defaultdict(list)
    
    for row in peak.itertuples(index=False, name=None):
        chrom = str(row[0])
        summit_abs = int(row[1]) + int(row[9])
        summits_by_chrom[chrom].append(summit_abs)

    tasks = []
    for chrom, summits in summits_by_chrom.items():
        tasks.append((chrom, summits, bam_path_str))

    global_total = 0
    global_overlap = 0
    global_fully_cover = 0

    print(f"Launching parallel processing across {len(tasks)} chromosomes...")
    
    with concurrent.futures.ProcessPoolExecutor() as executor:
        for total_c, overlap_c, full_c in tqdm(executor.map(process_chromosome, tasks), total=len(tasks), desc="Chromosomes"):
            global_total += total_c
            global_overlap += overlap_c
            global_fully_cover += full_c

    if global_total > 0:
        frac_overlap = global_overlap / global_total
        frac_fully_cover = global_fully_cover / global_total
        frac_cover_given_overlap = (global_fully_cover / global_overlap) if global_overlap > 0 else 0
    else:
        frac_overlap = frac_fully_cover = frac_cover_given_overlap = 0

    print("\n--- Genome-wide Fragment Statistics (Original Logic, Multi-Core) ---")
    print(f"Total Unique Fragments in Regions: {global_total:,}")
    print("-" * 55)
    print(f"Overlaps ±100bp Window:  {global_overlap:,} ({frac_overlap:.1%})")
    print(f"Fully Covers ±100bp:     {global_fully_cover:,} ({frac_fully_cover:.1%})")
    print("-" * 55)
    print(f"Of all window-overlapping reads, {frac_cover_given_overlap:.1%} fully cover the entire 200bp region.")