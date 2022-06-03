
```{bash}
spades -1 reads.ALL.prueba.left.fq.gz.PwU.qtrim.fq -2 reads.ALL.prueba.right.fq.gz.PwU.qtrim.fq -t 4 -o 
``` 
-Counting full length transcripts 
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

