# BLASTp to identify matches between literature sequences and enriched MAG proteomes

## Annotated MAG 165 and 171 with DRAM on KBase webserver (https://www.kbase.us/) prior to analysis and proteomes were concatenated to enriched_MAG_proteomes.fasta
## Enzyme sequences with reported activity on plastics or plasticizers were gathered into reported_enzyme_sequences.fasta
blastp -query reported_enzyme_sequences.fasta -subject enriched_MAG_proteomes.fasta -out plastic_degraders_in_enriched_MAGs.txt -outfmt 6

# Phylogeny construction

mkdir MAGs
## Copied all mealworm and superworm MAGs into MAGs directory
mkdir markers
mkdir aligned_markers
gtdbtk identify --genome_dir MAGs/ --out_dir markers/ --extension fasta --cpus 16 --write_single_copy_genes
gtdbtk align --identify_dir markers/ --out_dir aligned_markers/ --skip_gtdb_refs --rnd_seed 97 --cpus 16
cp aligned_markers/align/gtdbtk.bac120.user_msa.fasta.gz .
gunzip gtdbtk.bac120.user_msa.fasta.gz
iqtree2 -s gtdbtk.bac120.user_msa.fasta -m MF -T 16 --prefix model
best_model=$(grep 'Best-fit' model.log | cut -f3 -d' ') # LG+F+R8
iqtree2 -s gtdbtk.bac120.user_msa.fasta -m $best_model --alrt 1000 -J 1000 --jack-prop 0.4 -T 16 --prefix Phylogeny