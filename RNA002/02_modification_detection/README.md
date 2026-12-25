# RNA002 m6A modification detection with f5c + m6Anet (SLURM)

Per sample (read from a four-column list file:
sample_ID<TAB>fast5_dir<TAB>fastq<TAB>sorted_bam):
   1. f5c index        : index FASTQ against FAST5 signal
   2. f5c eventalign   : align nanopolish events to the transcriptome (--rna)
   3. m6anet dataprep  : prepare eventalign output for the model
   4. m6anet inference : per-site m6A probability (data.result.csv, the input of the downstream R analysis)

Requirements:conda env: m6anet_env (f5c, m6Anet)
