Imagen chula https://upload.wikimedia.org/wikipedia/commons/thumb/5/53/K-mer-example.png/700px-K-mer-example.png 
## Spades command line
See information of commands in https://cab.spbu.ru/files/release3.15.4/manual.html#sec3.2   
Recommended by https://mail.google.com/mail/u/0/?pli=1#search/github/FMfcgzGpGSxHRzJXZklchtcBjMqdMDGd 
```{bash}
Command line: /volumen1/pilar/anaconda3/envs/GVA-SPAdes/bin/spades.py	--s1	/volumen1/pilar/Trinity/trinity_prueba2/reads.ALL.prueba.left.fq.gz	--s2	/volumen1/pilar/Trinity/trinity_prueba2/reads.ALL.prueba.right.fq.gz	-t	64	-o	/volumen1/pilar/Trinity/trinity_prueba2/trinity3/FILE_file	--only-assembler	--tmp-dir	/volumen1/pilar/Trinity/trinity_prueba2/trinity3/file_kk

spades.py --s1 ../reads.ALL.prueba.left.fq.gz --s2 ../reads.ALL.prueba.right.fq.gz -t 64 -o FILE_file --only-assembler --tmp-dir file_kk

perl ../TrinityStats.pl scaffolds.fasta > scaffolds_stats.log

```
