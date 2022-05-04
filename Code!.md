## Assembly de novo with Trinity  
```{bash}  
cat *R1.fastq > reads.ALL.left.fq
cat *R2.fastq > reads.ALL.rigth.fq
Trinity --seqType fq --max_memory 100G --left reads.ALL.left.fq.gz --right reads.ALL.right.fq.gz --CPU 32 --trimmomatic
```

### Eliminate redundance transcripts
#Trinity code perl
```{bash}
perl /volumen1/pilar/trinityrnaseq/util/misc/get_longest_isoform_seq_per_trinity_gene.pl Trinity.fasta > Trinity.longest.fasta
```

### Assembly statistics 
```{bash}
TrinityStats.pl Trinity.longest.fasta > TrinityStatsLONGEST.log
``` 

## Transcripts quantitation with Kallisto 
##with align_and_estimate_abundance.pl##
```{bash}
perl /usr/lib/trinityrnaseq/util/align_and_estimate_abundance.pl --seqType fq --samples_file samples_described.txt --transcripts Trinity.longest2.fasta --est_method kallisto --trinity_mode --prep_reference --thread_count 8 --output_dir kallisto2
```

##without aling_and_estimate_abundance.pl 
```{bash}
kallisto index -i Trinity.idx Trinity.fasta
kallisto quant -i Trinity_kallisto_index -t 32 -b 500 -o kallisto_counts/controlCG control-CG-pool-1_S25.trim.R1.fastq	control-CG-pool-1_S25.trim.R2.fastq
```

### Expression matrix
##abundance_and_estimates_to_matrix.pl
```{bash}
perl /usr/lib/trinityrnaseq/util/abundance_estimates_to_matrix.pl --est_method kallisto --gene_trans_map Trinity.longest2.fasta.gene_trans_map --out_prefix kallisto2 --name_sample_by_basedir kallisto_quant2/kallisto-control-cg-rep1/abundance.tsv kallisto_quant2/kallisto-control-cg-rep2/abundance.tsv kallisto_quant2/kallisto-control-cg-rep3/abundance.tsv kallisto_quant2/kallisto-control-cg-rep4/abundance.tsv kallisto_quant2/kallisto-G2r-CG-rep1/abundance.tsv kallisto_quant2/kallisto-G2r-CG-rep4/abundance.tsv kallisto_quant2/kallisto-G2r-CG-rep3/abundance.tsv kallisto_quant2/kallisto-G2r-CG-rep2/abundance.tsv
```

----------------------------------------------------------------------------------------------------------------------

## Differential expression analysis
```{bash}
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/run_DE_analysis.pl 
--matrix kallisto.isoform.counts.matrix 
--method edgeR 
--samples_file samples_described.txt
```
### Extract DET clusters
```{bash}
cd edgeR.92055.dir
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/analyze_diff_expr.pl 
--matrix ../kallisto.isoform.TMM.EXPR.matrix -P 1e-3 -C 2
``` 

-----------------------------------------------------------------------------------------------------------------------
## Functional annotation and enrichment analysis
```{bash} 
cd Trinotate perl /usr/lib/transdecoder/TransDecoder.LongOrfs -t ../all_sequences/Trinity_bueno/Trinity.longest2.fasta
perl /usr/lib/transdecoder/TransDecoder.Predict -t ../all_sequences/Trinity_bueno/Trinity.longest2.fasta
``` 

```{bash}
$TRINOTATE_HOME/admin/Build_Trinotate_Boilerplate_SQLite_db.pl  Trinotate

cd Descargas/Trinotate-Trinotate-v3.2.2
blastx -query ../../Escritorio/TRINITY/Trinity.longest2.fasta -db uniprot_sprot.pep -num_threads 8 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 -out blastx.out 
blastp -query ../../Escritorio/TRINITY/Trinity.longest2.fasta.transdecoder.pep -db uniprot_sprot.pep -num_threads 8 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 -out blastp.out   

cd Trinity/trinity_prueba2/trinity2/blast
hmmscan --cpu 32 --domtblout TrinotatePFAM.out Pfam-A.hmm Trinity.fasta.transdecoder.pep
```

```{bash}
##Hecho desde el servidor
cd Trinity/trinity_prueba2/trinity2/blast
Trinotate Trinotate.sqlite init --gene_trans_map Trinity.fasta.gene_trans_map --transcript_fasta Trinity.longest2.fasta --transdecoder_pep Trinity.longest2.fasta.transdecoder.pep

#Load the various outputs generated earlier: 
Trinotate Trinotate.sqlite LOAD_swissprot_blastx blastx.out

Trinotate Trinotate.sqlite LOAD_swissprot_blastp blastp.out

Trinotate Trinotate.sqlite LOAD_pfam TrinotatePFAM.out
```

```{bash}
Trinotate Trinotate.sqlite report > Trinotate.xls 
```

```{bash}
#Extract the GO terms based on the gene identifiers:
 perl ../../Descargas/Trinotate-Trinotate-v3.2.2/util/extract_GO_assignments_from_Trinotate_xls.pl --Trinotate_xls Trinotate.xls -T -I > Trinotate.go

#Generate a file containing the lengths of each of our assembled transcripts like so:
 /usr/lib/trinityrnaseq/util/misc/fasta_seq_length.pl Trinity.longest2.fasta > Trinity.seq3Lengths

# run GOseq on those transcripts that were defined as differentially expressed according to our earlier thresholds
 cd edgeR.92055.dir
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/analyze_diff_expr.pl 
--matrix ../kallisto.isoform.TMM.EXPR.matrix 
--samples ../samples_described.txt -P 1e-3 -C 2 
--examine_GO_enrichment -
-GO_annot ../Trinotate.go 
--gene_lengths ../Trinity.seq3Lengths
```