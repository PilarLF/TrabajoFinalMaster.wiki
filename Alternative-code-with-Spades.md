## Assembly
```{bash}
spades -1 reads.ALL.prueba.left.fq.gz.PwU.qtrim.fq -2 reads.ALL.prueba.right.fq.gz.PwU.qtrim.fq -t 4 -o 
``` 
## Quality assembly  

### Counting full length transcripts 
(pc) 
```{bash}
~/Escritorio/TRINITY/tophit$ perl /home/pilofer/Descargas//trinityrnaseq-v2.14.0.FULL/trinityrnaseq-v2.14.0/util/analyze_blastPlus_topHit_coverage.pl blast_scaffolds.out scaffolds.fasta uniprot_sprot.pep

```
Resultado:
#hit_pct_cov_bin	count_in_bin	>bin_below
100	3391	3391
90	1302	4693
80	987	5680
70	809	6489
60	891	7380
50	1050	8430
40	1284	9714
30	1864	11578
20	2413	13991
10	1520	15511

Esto significa que 3391 proteínas cubiertas por al menos el 90% en su longitud. 

```{bash}
Lo mismo para Trinity.longest2.fasta
~/Escritorio/TRINITY$ perl /home/pilofer/Descargas//trinityrnaseq-v2.14.0.FULL/trinityrnaseq-v2.14.0/util/analyze_blastPlus_topHit_coverage.pl trinotate/blastx.out Trinity.longest2.fasta tophit/uniprot_sprot.pep
```

#hit_pct_cov_bin	count_in_bin	>bin_below
100	2864	2864
90	1029	3893
80	700	4593
70	649	5242
60	688	5930
50	769	6699
40	1002	7701
30	1425	9126
20	2174	11300
10	1589	12889

## Annotation
### BLAST
cd admin
perl Build_Trinotate_Boilerplate_SQLite_db.pl Trinotate
cd ..
cd Trinity/trinity_prueba2/trinity3/blast/Trinotate-Trinotate-v3.2.2
 blastx -query ../../FILE_file/scaffolds.fasta -db uniprot_sprot.pep -num_threads 64 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 > blast_scaffolds.out
blastp -query ../../FILE_file/scaffolds.fasta -db uniprot_sprot.pep -num_threads 64 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 > blastp_scaffolds.out

## Quanification and differential expression analysis
### Kallisto
```{bash}
 perl /volumen1/pilar/trinityrnaseq/util/align_and_estimate_abundance.pl --seqType fq --samples_file ../samples_described.txt --transcripts scaffolds.fasta --est_method kallisto --trinity_mode --prep_reference --thread_count 64 --output_dir kallisto_spades


perl /usr/lib/trinityrnaseq/util/abundance_estimates_to_matrix.pl --est_method kallisto --out_prefix kallisto_scaffolds --gene_trans_map none --name_sample_by_basedir kallisto-control-cg-rep1/abundance.tsv kallisto-control-cg-rep2/abundance.tsv kallisto-control-cg-rep3/abundance.tsv kallisto-control-cg-rep4/abundance.tsv kallisto-G2r-CG-rep1/abundance.tsv kallisto-G2r-CG-rep4/abundance.tsv kallisto-G2r-CG-rep3/abundance.tsv kallisto-G2r-CG-rep2/abundance.tsv 

perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/run_DE_analysis.pl --matrix kallisto_scaffolds.isoform.counts.matrix --method edgeR --samples_file samples_described.txt


``` 

