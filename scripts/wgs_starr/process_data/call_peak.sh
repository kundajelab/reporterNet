#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,normal

dna_dir=""
dna_bam=""
rna_dir=""
rna_bam=""
peak_calling_type=""
peak_output_dir=""
peak_file_prefix=""

# Parse command line options
while [[ $# -gt 0 ]]; do
    case "$1" in
        -peak_output_dir=*)
            peak_output_dir="${1#*=}"
            ;;
        -dna_dir=*)
            dna_dir="${1#*=}"
            ;;
        -rna_dir=*)
            rna_dir="${1#*=}"
            ;;
        -dna_bam=*)
            IFS=',' read -ra dna_bam <<< "${1#*=}"
            ;;
        -rna_bam=*)
            IFS=',' read -ra rna_bam <<< "${1#*=}"
            ;;
        -peak_calling_type=*)
            peak_calling_type="${1#*=}"
            ;;
        -peak_file_prefix=*)
            peak_file_prefix="${1#*=}"
            ;;
        *)
            IFS="=" read -ra parts <<< "$1"
            echo "Invalid option: "${parts[0]}""
            exit 1
            ;;
    esac
    shift
done
echo "dna_dir: $dna_dir"
echo "dna_bam: ${dna_bam[@]}"
echo "rna_dir: $rna_dir"
echo "rna_bam: ${rna_bam[@]}"
echo "peak_output_dir: $peak_output_dir"
mkdir -p $peak_output_dir

if [ "$peak_calling_type" == "dna" ]; then
    echo ""
    echo "peak calling for DNA library"
    dna_full_paths=()
    for bam in "${dna_bam[@]}"; do
        # Append directory path to each file and store in the array
        dna_full_paths+=("$dna_dir/$bam")
    done

    echo "macs3 callpeak -t ${dna_full_paths[@]} -n $peak_file_prefix --outdir $peak_output_dir -f BAMPE -g hs -p 1e-5 --keep-dup all -B --SPMR --call-summits"
    macs3 callpeak -t ${dna_full_paths[@]} -n $peak_file_prefix --outdir $peak_output_dir -f BAMPE -g hs -p 1e-5 --keep-dup all -B --SPMR --call-summits
elif [ "$peak_calling_type" == "rna" ]; then
    echo ""
    echo "peak calling for RNA library using DNA library as control"
    dna_full_paths=()
    for bam in "${dna_bam[@]}"; do
        # Append directory path to each file and store in the array
        dna_full_paths+=("$dna_dir/$bam")
    done

    rna_full_paths=()
    for bam in "${rna_bam[@]}"; do
        # Append directory path to each file and store in the array
        rna_full_paths+=("$rna_dir/$bam")
    done
    echo "macs3 callpeak -t ${rna_full_paths[@]} -c ${dna_full_paths[@]}  -n $peak_file_prefix --outdir $peak_output_dir -f BAMPE -g hs -p 1e-5 --keep-dup all -B --SPMR --call-summits"
    macs3 callpeak -t ${rna_full_paths[@]} -c ${dna_full_paths[@]}  -n $peak_file_prefix --outdir $peak_output_dir -f BAMPE -g hs -p 1e-5 --keep-dup all -B --SPMR --call-summits
else
    echo "invalid option for peak_calling_type: $peak_calling_type"
fi
