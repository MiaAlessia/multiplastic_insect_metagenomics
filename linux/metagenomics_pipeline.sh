#!/bin/bash
set -e

# Default values
input_list=""
reference_genome="organism"
thread_count=8
map_to_reference=0
file_count=0001
metabat_min=2500
min_contig=2500
min_contig_suffix=$(awk "BEGIN { printf \"%.1fK\", $min_contig / 1000 }")
megahit=0
kraken=1
eukaryotic_MAGs=1
maxbin_iter=50
vamb=1
cuda=0
mmseq=1
gtdb=1
RAM=100
binning=1
RAM_megahit=0.9
# Function to display script usage
usage() {
  echo "Usage: ./metagenomics_pipeline.sh [-i <file> | --input_list <file>] [-r <file> | --reference_genome <file>] [-t <num> | --thread_count <num>] [-R <num> | --RAM <num>] [-m <0|1>| --map_to_reference <0|1>] [-f <num> | --file_count <num>] [-b <num> | --metabat_min <num>] [-x <num> | --maxbin_iter <num>] [-n <num> | --min_contig <num>] [-M <0|1> | --megahit <0|1>] [-k <0|1> | --kraken <0|1>] [-e <0|1> | --eukaryotic_MAGs <0|1>] [-v <0|1> | --vamb <0|1>] [-c <0|1> | --cuda <0|1>] [-q <0|1> | --mmseq <0|1>] [-g <0|1> | --gtdb <0|1>] [-B <0|1> | --binning <0|1>]"
  echo "Options:"
  echo "  -h, --help                     Display help message"
  echo "  -i, --input_list <file>:       Path to the input file list formatted as a tab-delimited file consisting of three columns: (i) the name of the sample, (ii) the name of the forward read fastq file, (iii) the name of the reverse read fastq file"
  echo "  -r, --reference_genome <file>: Path to the reference genome file"
  echo "  -t, --thread_count <num>:      Number of threads to use (default: 8)"
  echo "  -R, --RAM <num>:               RAM limit in Gb (default: 100 Gb)"
  echo "  -m, --map_to_reference <0|1>:  Perform mapping to reference (default: 0)"
  echo "  -f, --file_count <num>:        Indicate what number to start the MAG numbering at (default: 0001)"
  echo "  -b, --metabat_min <num>:       Minimum size of a contig for binning (should be >=1500) (default: 2500)"
  echo "  -x, --maxbin_iter <num>:       Maximum number of iterations that maxbin2 should run (default: 50)"
  echo "  -n, --min_contig <num>:        Extract contigs longer than (default: 2500 bp)"
  echo "  -M, --megahit <0|1>:           Use megahit as the assembler instead of SPAdes (default: use spades)" 
  echo "  -a, --RAM_megahit <num>:       Specify the fraction (as a decimal) of RAM available to use when running megahit (default: 0.9)"
  echo "  -k, --kraken <0|1>:            Run kraken/braken? (default: 1 (true)) "
  echo "  -e, --eukaryotic_MAGs <0|1>:   Identify eukaryotic MAGs? (default: 1 (true))"
  echo "  -v, --vamb <0|1>:              Use vamb as an additional binner (default: 1 (true))"
  echo "  -c, --cuda <0|1>:              Use cuda parameter in vamb to use GPU to train & cluster (default: 0 (false))"
  echo "  -q, --mmseq <0|1>:             Conduct taxonomic classifcation using MMSeq (default: 1 (true))"
  echo "  -g, --gtdb <0|1>:              Conduct taxonomic classifcation using GTDB-tk (default: 1 (true))"
  echo "  -B, --binning <0|1>:           Go through the full binning process (i.e., metabat, maxbin, concoct, vamb, das_tool, drep, etc.)? (default: 1 (true))"
  echo "final MAGs found at binning/final_MAGs/"
}
# Parse command-line options using getopt
OPTS=$(getopt -o hi:r:t:R:m:b:f:x:n:M:k:e:v:c:q:g:B:a: --long help,input_list:,reference_genome:,thread_count:,RAM:,map_to_reference:,metabat_min:,file_count:,maxbin_iter:,min_contig:,megahit:,kraken:,eukaryotic_MAGs:,vamb:,cuda:,mmseq:,gtdb:,binning:,RAM_megahit: -n 'metagenomics_pipeline.sh' -- "$@")
if [ $? -ne 0 ]; then
  usage
  exit 1
fi

eval set -- "$OPTS"

# Process command-line options
while true; do
  case "$1" in
    -h | --help)
      usage
      exit 0
      ;;
    -i | --input_list)
      input_list="$2"
      shift 2
      ;;
    -r | --reference_genome)
      reference_genome="$2"
      shift 2
      ;;
    -t | --thread_count)
      thread_count="$2"
      shift 2
      ;;
    -R | --RAM)
      ram="$2"
      shift 2
      ;;
     -a | --RAM_megahit)
      RAM_megahit="$2"
      shift 2
      ;;
    -m | --map_to_reference)
	if [ "$2" == "1" ]; then
        map_to_reference=1
      elif [ "$2" == "0" ]; then
        map_to_reference=0
      else
        echo "Invalid argument for -m option: "$2"" >&2
        usage
        exit 1
	fi
      shift 2
      ;;
    -f | --file_count)
      file_count="$2"
      shift 2
      ;;
    -b | --metabat_min)
      metabat_min="$2"
      shift 2
      ;;
    -x | --maxbin_iter)
      maxbin_iter="$2"
      shift 2
      ;;
    -c | --min_contig)
      min_contig="$2"
      shift 2
      ;;
     -M | --megahit)
      if [ "$2" == "1" ]; then
        megahit=1
      elif [ "$2" == "0" ]; then
        megahit=0
      else
        echo "Invalid argument for -M option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
     -k | --kraken)
      if [ "$2" == "1" ]; then
        kraken=1
      elif [ "$2" == "0" ]; then
        kraken=0
      else
        echo "Invalid argument for -k option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
     -e | --eukaryotic_MAGs)
      if [ "$2" == "1" ]; then
        eukaryotic_MAGs=1
      elif [ "$2" == "0" ]; then
        eukaryotic_MAGs=0
      else
        echo "Invalid argument for -e option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
      -v | --vamb)
      if [ "$2" == "1" ]; then
        vamb=1
      elif [ "$2" == "0" ]; then
        vamb=0
      else
        echo "Invalid argument for -v option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
      -c | --cuda)
      if [ "$2" == "1" ]; then
        cuda=1
      elif [ "$2" == "0" ]; then
        cuda=0
      else
        echo "Invalid argument for -c option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
    -q | --mmseq)
      if [ "$2" == "1" ]; then
        mmseq=1
      elif [ "$2" == "0" ]; then
        mmseq=0
      else
        echo "Invalid argument for -q option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
    -g | --gtdb)
      if [ "$2" == "1" ]; then
        gtdb=1
      elif [ "$2" == "0" ]; then
        gtdb=0
      else
        echo "Invalid argument for -g option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
    -B | --binning)
      if [ "$2" == "1" ]; then
        binning=1
      elif [ "$2" == "0" ]; then
        binning=0
        eukaryotic_MAGs=0
        vamb=0
      else
        echo "Invalid argument for -B option: $2" >&2
        usage
      exit 1
      fi
      shift 2
      ;;
    --)
      shift
      break
      ;;
    *)
      echo "Invalid option: $1" >&2
      usage
      exit 1
      ;;
  esac
done
# Shift the options so that the positional parameters are left
shift $((OPTIND - 1))
# Check if required arguments are provided
if [[ -z $input_list ]]; then
  echo "Error: Missing required arguments"
  usage
  exit 1
fi
if [[ $map_to_reference -eq 1 ]]; then
  if [[ -z $reference_genome ]]; then
    echo "Error: Reference genome (--reference_genome) is required for mapping to reference."
    exit 1
  fi
fi
if [[ $cuda == 1 ]]; then
  if [[ $vamb == 0 ]]; then
    echo "Error: Vamb (-v 1) is required for cuda (-c 1)."
    exit 1
  fi
fi
if [[ $vamb == 1 ]]; then
  if [[ $binning == 0 ]]; then
    echo "Error: binning (-B 1) is required for vamb (-v 1)."
    exit 1
  fi
fi
##Make directories
directories=("kraken2_output" "kraken2_bacteria_output" "read_preprocessing" "read_preprocessing/bbduk_output" "read_preprocessing/trimmomatic_output" "read_preprocessing/reference_genome" "read_preprocessing/reference_alignments" "read_preprocessing/cleaned_reads" "metagenome_assemblies_100" "metagenome_assemblies_100/stats" "metagenome_assemblies_100/reduced_assemblies" "binning" "binning/dRep_input" "binning/dRep_output" "binning/final_MAGs")
for dir in "${directories[@]}"; do
  if [ ! -d "$dir" ]; then
    mkdir "$dir" # create directory if it doesn't exist
  fi
done
while IFS=$'\t' read -r sample_name forward_reads reverse_reads
do
  # Process the columns as needed
  echo "Sample Name: $sample_name"
  echo "Forward Reads: $forward_reads"
  echo "Reverse Reads: $reverse_reads"
  ##Preliminary taxonomic classifcation
if [[ "$kraken" == "1" ]]; then
    #Kraken2
    kraken2 --db /home/Bioinformatics_programs/kraken2/database/ --threads "$thread_count" --paired --report kraken2_output/"$sample_name".kreport "$forward_reads" "$reverse_reads" > kraken2_output/"$sample_name".kraken
    bracken -d /home/Bioinformatics_programs/kraken2/database/ -i kraken2_output/"$sample_name".kreport -o kraken2_output/"$sample_name".species.bracken -w kraken2_output/"$sample_name".species.kreport2 -r 151 -l S
    sed 's/ /_/g' kraken2_output/"$sample_name".species.bracken | sort -g -r -k7,7 > kraken2_output/"$sample_name".species.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database/ -i kraken2_output/"$sample_name".kreport -o kraken2_output/"$sample_name".domain.bracken -w kraken2_output/"$sample_name".domain.kreport2 -r 151 -l D
    sed 's/ /_/g' kraken2_output/"$sample_name".domain.bracken | sort -g -r -k7,7 > kraken2_output/"$sample_name".domain.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database/ -i kraken2_output/"$sample_name".kreport -o kraken2_output/"$sample_name".phylum.bracken -w kraken2_output/"$sample_name".phylum.kreport2 -r 151 -l P
    sed 's/ /_/g' kraken2_output/"$sample_name".phylum.bracken | sort -g -r -k7,7 > kraken2_output/"$sample_name".phylum.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database/ -i kraken2_output/"$sample_name".kreport -o kraken2_output/"$sample_name".genus.bracken -w kraken2_output/"$sample_name".genus.kreport2 -r 151 -l G
    sed 's/ /_/g' kraken2_output/"$sample_name".genus.bracken | sort -g -r -k7,7 > kraken2_output/"$sample_name".genus.bracken.sorted
    #Kraken2_bacteria
    kraken2 --db /home/Bioinformatics_programs/kraken2/database_bacteria/ --threads "$thread_count" --paired --report kraken2_bacteria_output/"$sample_name".kreport "$forward_reads" "$reverse_reads" > kraken2_bacteria_output/"$sample_name".kraken
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".phylum.bracken -w kraken2_bacteria_output/"$sample_name".phylum.kreport2 -r 151 -l P
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".phylum.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".phylum.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".class.bracken -w kraken2_bacteria_output/"$sample_name".class.kreport2 -r 151 -l C
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".class.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".class.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".order.bracken -w kraken2_bacteria_output/"$sample_name".order.kreport2 -r 151 -l O
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".order.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".order.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".family.bracken -w kraken2_bacteria_output/"$sample_name".family.kreport2 -r 151 -l F
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".family.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".family.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".genus.bracken -w kraken2_bacteria_output/"$sample_name".genus.kreport2 -r 151 -l G
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".genus.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".genus.bracken.sorted
    bracken -d /home/Bioinformatics_programs/kraken2/database_bacteria/ -i kraken2_bacteria_output/"$sample_name".kreport -o kraken2_bacteria_output/"$sample_name".species.bracken -w kraken2_bacteria_output/"$sample_name".species.kreport2 -r 151 -l S
    sed 's/ /_/g' kraken2_bacteria_output/"$sample_name".species.bracken | sort -g -r -k7,7 > kraken2_bacteria_output/"$sample_name".species.bracken.sorted
  #Compress kraken output
  pigz -p "$thread_count" kraken2_output/*.kraken
  else
	echo "Kraken skipped"
fi
  ## Preprocess illumina reads
  #bbduk: adatper and quality trimming
  bbduk.sh in="$forward_reads" in2="$reverse_reads" ref=adapters,artifacts,phix,lambda out=read_preprocessing/bbduk_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.fastq.gz out2=read_preprocessing/bbduk_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.fastq.gz t="$thread_count"
  #Trimmomatic
  java -jar /home/Bioinformatics_programs/Trimmomatic-0.39/trimmomatic-0.39.jar PE -threads "$thread_count" read_preprocessing/bbduk_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.fastq.gz read_preprocessing/bbduk_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.fastq.gz read_preprocessing/trimmomatic_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.trimmed.fastq.gz read_preprocessing/trimmomatic_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.unpaired.fastq.gz read_preprocessing/trimmomatic_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.trimmed.fastq.gz read_preprocessing/trimmomatic_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.unpaired.fastq.gz LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
  # Perform mapping to reference if map_to_reference is 1
  if [[ $map_to_reference == 1 ]]; then
    echo "Performing mapping to reference..."
      #Get reference genome
      cp "$reference_genome" read_preprocessing/reference_genome/
      sed -i 's/a/A/g' "$reference_genome" # unmask, just in case
      sed -i 's/t/T/g' "$reference_genome" # unmask, just in case
      sed -i 's/g/G/g' "$reference_genome" # unmask, just in case
      sed -i 's/c/C/g' "$reference_genome" # unmask, just in case
      #Bowtie2
      bowtie2-build --threads "$thread_count" "$reference_genome" read_preprocessing/reference_genome/"$(basename "$reference_genome" .fasta)" # build bowtie2 database  
      # Map all reads to the corresponding insect genome
      bowtie2 -p "$thread_count" -x read_preprocessing/reference_genome/"$(basename "$reference_genome" .fasta)" -1 read_preprocessing/trimmomatic_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.trimmed.fastq.gz -2 read_preprocessing/trimmomatic_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.trimmed.fastq.gz 2> read_preprocessing/reference_alignments/"$sample_name".txt | samtools view -Sb -@ "$thread_count" -o read_preprocessing/reference_alignments/"$sample_name".bam
      #Extract unmapped reads
      samtools view -@ "$thread_count" -f 12 -F 256 read_preprocessing/reference_alignments/"$sample_name".bam | cut -f1,1 > read_preprocessing/reference_alignments/"$sample_name".unaligned.txt
      sort -u --parallel="$thread_count" read_preprocessing/reference_alignments/"$sample_name".unaligned.txt > read_preprocessing/reference_alignments/"$sample_name".unaligned.sorted.txt
      pullseq -i read_preprocessing/trimmomatic_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.trimmed.fastq.gz -n read_preprocessing/reference_alignments/"$sample_name".unaligned.sorted.txt > read_preprocessing/cleaned_reads/"$(basename "$forward_reads" .fastq.gz)".cleaned.fastq
      pullseq -i read_preprocessing/trimmomatic_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.trimmed.fastq.gz -n read_preprocessing/reference_alignments/"$sample_name".unaligned.sorted.txt > read_preprocessing/cleaned_reads/"$(basename "$reverse_reads" .fastq.gz)".cleaned.fastq
      #Compress all cleaned read files
      pigz -p "$thread_count" -r read_preprocessing/cleaned_reads/*.fastq # compress all cleaned read files
  else
    echo "Skipping mapping to reference..."
    #Copy trimmomatic output to cleaned_reads (used in binning )
    cp read_preprocessing/trimmomatic_output/"$(basename "$forward_reads" .fastq.gz)".bbduk.trimmed.fastq.gz read_preprocessing/cleaned_reads/"$(basename "$forward_reads" .fastq.gz)".cleaned.fastq.gz
    cp read_preprocessing/trimmomatic_output/"$(basename "$reverse_reads" .fastq.gz)".bbduk.trimmed.fastq.gz read_preprocessing/cleaned_reads/"$(basename "$reverse_reads" .fastq.gz)".cleaned.fastq.gz
  fi
    #Prepare metagenome assemblies
  if [[ $megahit == 1 ]]; then
    echo "Using Megahit as the assembler"
    megahit -1 read_preprocessing/cleaned_reads/"$(basename "$forward_reads" .fastq.gz)".cleaned.fastq.gz -2 read_preprocessing/cleaned_reads/"$(basename "$reverse_reads" .fastq.gz)".cleaned.fastq.gz -t "$thread_count" -o metagenome_assemblies_100/"$sample_name"/ —-presets meta-large -m ""$RAM"*10^9"
    #Stats
    stats.sh metagenome_assemblies_100/"$sample_name"/final.contigs.fa > metagenome_assemblies_100/stats/"$sample_name".txt
    #Reduced assemblies
    if [[ $mmseq == 1 ]]; then
      pullseq -i metagenome_assemblies_100/"$sample_name"/final.contigs.fa -m "$min_contig" > metagenome_assemblies_100/"$sample_name"/"$sample_name"_"$min_contig_suffix"_unformatted.fasta
      python /home/Bioinformatics_programs/metagenomics-pipeline/format_megahit.py metagenome_assemblies_100/"$sample_name"/"$sample_name"_"$min_contig_suffix"_unformatted.fasta metagenome_assemblies_100/reduced_assemblies/"$sample_name"_"$min_contig_suffix".fasta #reformat the megahit output so krona plot can be generated after mmseq (format_megahit.py path/to/input/file path/to/output/file)
    else
      pullseq -i metagenome_assemblies_100/"$sample_name"/final.contigs.fa -m "$min_contig" > metagenome_assemblies_100/reduced_assemblies/"$sample_name"_"$min_contig_suffix".fasta
    fi
else
    #Spades
   echo "Using SPAdes as the assembler"
    spades.py -m "$RAM" --tmp-dir temp-dir -o metagenome_assemblies_100/"$sample_name"/ --only-assembler -k 33,55,77,99,127 --meta -t "$thread_count"  -1 read_preprocessing/cleaned_reads/"$(basename "$forward_reads" .fastq.gz)".cleaned.fastq.gz -2 read_preprocessing/cleaned_reads/"$(basename "$reverse_reads" .fastq.gz)".cleaned.fastq.gz
    rm -rf temp-dir/
    #Stats
    stats.sh metagenome_assemblies_100/"$sample_name"/scaffolds.fasta > metagenome_assemblies_100/stats/"$sample_name".txt
    #Reduced assemblies
    pullseq -i metagenome_assemblies_100/"$sample_name"/scaffolds.fasta -m "$min_contig" > metagenome_assemblies_100/reduced_assemblies/"$sample_name"_"$min_contig_suffix".fasta  
  fi
done < "$input_list"
if [[ "$kraken" == "1" ]]; then
  #Combine at each level of analysis (Species, Genus, Phylum, Domain)
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_output/*.species.bracken -o kraken2_output/combined.species.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_output/*.domain.bracken -o kraken2_output/combined.domain.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_output/*.phylum.bracken -o kraken2_output/combined.phylum.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_output/*.genus.bracken -o kraken2_output/combined.genus.bracken
  #Combine at each level of analysis (Phylum, Class, Order, Family, Genus, Species)
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.phylum.bracken -o kraken2_bacteria_output/combined.phylum.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.class.bracken -o kraken2_bacteria_output/combined.class.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.order.bracken -o kraken2_bacteria_output/combined.order.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.family.bracken -o kraken2_bacteria_output/combined.family.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.genus.bracken -o kraken2_bacteria_output/combined.genus.bracken
  python2.7 /home/Bioinformatics_programs/Bracken/analysis_scripts/combine_bracken_outputs.py --files kraken2_bacteria_output/*.species.bracken -o kraken2_bacteria_output/combined.species.bracken
else
        echo "Kraken skipped"
fi
  ##Binning
if [[ "$binning" == "1" ]]; then
  bash binning.sh -i "$input_list" -t "$thread_count" -m "$metabat_min" -x "$maxbin_iter" # bin the samples with MetaBat2, MaxBin2, CONCOCT, and DAS_Tool
  cp -r binning/DAS_Tool_output/*/*DASTool_bins binning/dRep_input/
	while IFS=$'\t' read -r sample_name forward_reads reverse_reads
	do
 	 rename "s/concoct/${sample_name}_concoct/" binning/dRep_input/"${sample_name}"_DASTool_bins/*
 	 rename "s/metabat/${sample_name}_metabat/" binning/dRep_input/"${sample_name}"_DASTool_bins/*
 	 rename "s/maxbin/${sample_name}_maxbin/" binning/dRep_input/"${sample_name}"_DASTool_bins/*
	done < "$input_list"
  # Run dRepk
  dRep dereplicate binning/dRep_output/ -g binning/dRep_input/*/*.fa binning/dRep_input/*/*.fna -p "$thread_count" -comp 70 -con 10
  # Rename MAGs
  perl /home/Bioinformatics_programs/miscellaneous/rename_MAGs.pl "$(basename "$reference_genome" .fasta)"_MAG binning/dRep_output/dereplicated_genomes/ binning/final_MAGs/ "$file_count"
else
  echo "Skipping binning (i.e., metabat, maxbin, concoct, vamb, das_tool, drep, etc.)"
fi
## Binnig for eukaryotic MAGs
if [[ "$binning" == "1" && "$eukaryotic_MAGs" == "1" ]]; then
  # Get the eukaryotic MAGs for mealworm
 directories_euk=("binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/" "binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/busco/" "binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/final/")
  for dir in "${directories_euk[@]}"; do
  if [ ! -d "$dir" ]; then
    mkdir "$dir" # create directory if it doesn't exist
  fi
  done
   #Get eukaryotic MAGs
  dRep dereplicate binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/ -g binning/dRep_input/*/*.fa -p "$thread_count" -comp 0 -con 100
  cd binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/dereplicated_genomes/

  for i in *.fa; do
    output_dir="../busco/$(basename "$i" .fa)"
    busco -i "$i" -o "$output_dir" -l eukaryota_odb10 -c 8 -m genome -f
    perl /home/Bioinformatics_programs/metagenomics-pipeline/get_euk.pl "$i"
  done
  cd ../../../../
  perl /home/Bioinformatics_programs/metagenomics-pipeline/rename_MAGs.pl "$(basename "$reference_genome" .fasta)"_MAG binning/dRep_output/"$(basename "$reference_genome" .fasta)"_euk/final/ binning/final_MAGs/ 53 > binning/final_MAGs/log_euk.txt
else
  echo "skipping identification of eukaryotic MAGs"
fi

#Taxonomic classfication of MAGS using MMseq
if [[ "$mmseq" == "1" ]]; then
  directories_mmseq=("query_DB" "mmseqs2_output" "krona_input" "krona_output")
  for dir in "${directories_mmseq[@]}"; do
    if [ ! -d "$dir" ]; then
      mkdir "$dir" # create directory if it doesn't exist
    fi
  done
  while IFS=$'\t' read -r sample_name forward_reads reverse_reads
  do
  # Convert your FASTA file containing query sequences and target sequences into a sequence DB ex. mmseqs createdb examples/QUERY.fasta queryDB and mmseqs createdb examples/DB.fasta targetDB
  mmseqs createdb metagenome_assemblies_100/reduced_assemblies/"$sample_name"_"$min_contig_suffix".fasta query_DB/"$sample_name"_"$min_contig_suffix"_DB
  # Using seqTaxDB for taxonomy assignment: mmseqs taxonomy queryDB seqTaxDB taxonomyResult tmp. Recall: If yes in the Taxonomy column of database on github page, all necessary files to use it as a valid seqTaxDB will be downloaded and prepared by the databases command
  mmseqs taxonomy query_DB/"$sample_name"_"$min_contig_suffix"_DB /home/Bioinformatics_programs/mmseqs/databases/swissprot mmseqs2_output/"$sample_name"_taxonomy tmp_taxonomy --search-type 3 --tax-lineage 1 --threads "$thread_count"
  # Convert taxonomy assignment output to tsv: mmseqs createtsv queryDB taxonomyResult taxonomyResult.tsv
  mmseqs createtsv query_DB/"$sample_name"_"$min_contig_suffix"_DB mmseqs2_output/"$sample_name"_taxonomy mmseqs2_output/"$sample_name"_taxonomy.tsv
  # to calculate the abundance of each scaffold: grep 'd_' path/to/taxonomy.tsv | cut -f1 | cut -f4,6 -d'_' | sed 's/_/\t/' | awk '{ print $1 * $2 }' > path/to/scaffold_abundance.txt
  grep 'd_' mmseqs2_output/"$sample_name"_taxonomy.tsv | cut -f1 | cut -f4,6 -d'_' | sed 's/_/\t/' | awk '{ print $1 * $2 }' > tmp_taxonomy/"$sample_name"_taxonomy_scaffold_abundance.txt 
  # to get the taxonomy of each scaffold: grep 'd_' path/to/taxonomy.tsv | cut -f9 | sed 's/-_cellular organisms;//g' | sed "s/;/\t/g" > path/to/full_taxonomy.txt
  grep 'd_' mmseqs2_output/"$sample_name"_taxonomy.tsv | cut -f9 | sed 's/-_cellular organisms;//g' | sed "s/;/\t/g" > tmp_taxonomy/"$sample_name"_scaffold_full_taxonomy.txt
  # remove unwanted taxonomic levels from the taxonomy: perl path/to/fixing_script path/to/input/full_taxonomy.txt > path/to/output/fixed_taxonomy.txt
  perl  /home/Bioinformatics_programs/metagenomics-pipeline/fix_mmseqs_taxonomy.pl tmp_taxonomy/"$sample_name"_scaffold_full_taxonomy.txt > tmp_taxonomy/"$sample_name"_scaffold_fixed_taxonomy.txt
  # merge scaffold_abundance.txt with fixed_taxonomy.txt into the krona_input.txt: paste path/to/scaffold_abundance_txt path/to/fixed_tax.txt > path/to/krona_input.txt
  paste tmp_taxonomy/"$sample_name"_taxonomy_scaffold_abundance.txt tmp_taxonomy/"$sample_name"_scaffold_fixed_taxonomy.txt > krona_input/"$sample_name".txt
  # generating the krona plot: ktImportText -o path/to/krona_output.html path/to/krona_input.txt
  ktImportText -o krona_output/"$sample_name".html krona_input/"$sample_name".txt
  done < "$input_list"
else
  echo "MMseq skipped"
fi
#Classificaiton with GTDB-tk
if [[ "$gtdb" == "1" ]]; then
  mkdir GTDB_classification/ # create directory to hold the GTDB-tk output
  gtdbtk classify_wf --genome_dir binning/final_MAGs/ --out_dir GTDB_classification/ -x fasta --mash_db /home/Bioinformatics_programs/GTDB-tk/gtdb.mash --prefix "$(basename "$reference_genome" .fasta)"_MAGs --cpus 12 --pplacer_cpus 12 --tmpdir GTDB_classification/tmp_dir/ # Run GTDB-tk for the MAGs
else
  echo "Skipping taxonomic classification with GTDB-tk"
fi
## Annotation with DRAM and done using KBase
