# Run metagenomics pipeline with mealworm data
metagenomics_pipeline.sh -i mealworm_gut.tsv -r mealworm.fasta -t 16 -m 1 -f 0091 -e 0 

# Run metagenomics pipeline with superworm data
metagenomics_pipeline.sh -i superworm_gut.tsv -r superworm.fasta -t 16 -m 1 -f 0101 -e 0 
