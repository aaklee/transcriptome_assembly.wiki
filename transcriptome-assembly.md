# pipeline to generate and analyze transcriptomic data from Sceletium nova (Aizoaceae)

## generate data
### 1. quality checking
`fastqc -t 16 /home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R1_001.fastq /home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R2_001.fastq`

### 2. quality trimming
`trimmomatic PE -threads 16 home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R1_001.fastq /home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R2_001.fastq Sceletium_nova.trim.1P.fastq Sceletium_nova.trim.1U.fastq Sceletium_nova.trim.2P.fastq Sceletium_nova.trim.2U.fastq ILLUMINACLIP:/panfs/roc/msisoft/trimmomatic/0.33//adapters/all_illumina_adapters.fa:2:30:7 SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:35` 

### 3. deduplication
`prinseq-lite.pl -verbose -fastq Sceletium_nova.trim.1P.fastq -fastq2 Sceletium_nova.trim.2P.fastq -derep 123 -out_good Sceletium_nova_dedup -out_bad null`

### 4. remove organellar reads
`bowtie2-build /home/yangya/lee02893/sceletium/Mesembryanthemum_crystallinum.cp.fa Mcry_cp`

`bowtie2 -x Mcry_cp -1 Sceletium_nova_dedup_1.fastq -2 Sceletium_nova_dedup_2.fastq -S Sceletium_cp.sam --un-conc Sceletium_bt2_unaligned_%.fastq`
`rm *.sam`

### 5. de novo transcriptome assembly
`Trinity --seqType fq --max_memory 200G --CPU 16 --verbose --left Sceletium_bt2_unaligned_1.fastq --right Sceletium_bt2_unaligned_2.fastq --output trinity_Sceletium_nova --full_cleanup`

### 6. transcriptome cleanup
identify and remove chimerically assembled transcripts, then retain the longest transcript from each assembly cluster.

`blastx -db /home/yangya/lee02893/blastdb/iceplant_protein -out Sceletium_nova_blastx.tsv -query trinity_Sceletium_nova.Trinity.fasta -num_threads 20 -evalue 10 -outfmt "6 qseqid qlen sseqid slen frames pident nident length mismatch gapopen qstart qend sstart send evalue bitscore" -max_target_seqs 100`

`python /home/yangya/lee02893/software/phylogenomic_dataset_construction/scripts/detect_chimera_from_blastx_modifed.py Sceletium_nova_blastx.tsv ./`

`python /home/yangya/lee02893/github/genomics_tools/transcriptome_tools/get_unigenes.py ./ ./`

### 7. translation
`TransDecoder.LongOrfs -t Sceletium_nova.unigenes.fasta`

`blastp -query Sceletium_nova.unigenes.fasta -db /home/yangya/lee02893/blastdb/iceplant_protein -max_target_seqs 1 -outfmt 6 -evalue 1e-5 -num_threads 8 > Sceletium_nova.longest_orfs.blastp`

`TransDecoder.Predict -t Sceletium_nova.unigenes.fasta --retain_blastp_hits Sceletium_nova.longest_orfs.blastp`

***your final transcriptome product will be the .pep and .cds files from transdecoder.***

we decided with these steps for functional transcriptome analysis to retain as many putative genes. if we wanted to use these data for phylogenomic analysis, we would be more aggressive with filtering steps pre-assembly, and cleaning steps post-assembly.

## analyze data
### 1. BLAST for known genes
you have two options here: set up a custom BLAST database on Geneious, or set up ncbi_blast+ on your local machine and BLAST through the command line.

option 1: instructions for geneious here: https://help.geneious.com/hc/en-us/articles/360044627372-How-can-I-BLAST-against-my-own-sequences-or-a-database-that-isn-t-part-of-NCBI-

option 2: local blast, using blastn as an example:
`makeblastdb -parse_seqids -in Sceletium_nova.unigenes.fasta.cds.fa -out Sceletium_nova.cds.blastdb -dbtype nucl`

`makeblastdb -parse_seqids -in Sceletium_nova.unigenes.fasta.pep.fa -out Sceletium_nova.pep.blastdb -dbtype prot`

`blastn -db blast_db -query query.fa -out out.blastn.csv -outfmt "10 qseqid sseqid pident qlen length mismatch gapopen qstart qend sstart send evalue bitscore"`

option 2.5: some helper scripts for local blast (https://github.com/aaklee/genomics_tools/):

`python blast_db.py -d blast_db -q query.fa -c t -s blastn`

`python get_hits.py -d blast_db -r blast_results.csv -p 0 -n 5`

### 2. transcript quantification
`salmon index -t Sceletium_nova.unigenes.fasta.cds.fa -i sceletium_nova_index`

`salmon quant -i sceletium_nova_index -l A -1 home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R1_001.fastq -2 /home/yangya/lee02893/sceletium/data/Sceletium_nova_S25_R2_001.fastq --validateMappings --gcBias`
