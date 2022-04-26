Visión general:

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Captura%20de%20pantalla%20de%202022-04-07%2012-39-17.png?raw=true" width="90%">    


<span style=color: red>    
Figura sacada de s1  
</span>

## 1. Ensamblaje de novo con Trinity

La línea de comandos ha sido:   
 
```{bash}
cat *R1.fastq > reads.ALL.left.fq  
cat *R2.fastq > reads.ALL.rigth.fq  
Trinity --seqType fq --max_memory 100G --left reads.ALL.left.fq.gz --right reads.ALL.right.fq.gz --CPU 32 --trimmomatic
```

Lo que se ha hecho, como vemos, es **unir** todas las lecturas, aún de tejidos diferentes, en un solo dataset. Como resultado, se obtiene el siguiente fichero:
`Trinity.fasta`

## 2. Eliminar transcritos redundantes

En Trinity.fasta se encuentran las reads, ahora ensambladas en contigs. Lo normal es obtener bastantes más contigs que los genes esperados, como consecuencia del splicing alternativo. Para eliminar esos transcritos redundantes, se puede mantener la isoforma más larga de cada "gen" mediante el "get_longest_isoform_seq_per_trinity_gene.pl" proporcionado por Trinity. De esta forma, lo que se obtiene es un **unigen**, o unitranscript, donde cada gen representa una colección de transcritos expresados. El **objetivo** de este paso es quedarnos solo con un dataset de secuencias realmente informativas y, además, manejable a nivel computacional. 
 
```{bash}
perl /volumen1/pilar/trinityrnaseq/util/misc/get_longest_isoform_seq_per_trinity_gene.pl Trinity.fasta > Trinity.longest.fasta
``` 
 
¿Por qué se filtra para quedarnos solo con los transcritos de mayor tamaño? Elegir las isoformas representativas puede hacerse, también, seleccionando aquellas con mayor soporte en las lecturas, escogiendo la isoforma que produce la secuencia de amino ácidos traducida más larga o, incluso, aquellas secuencias codificantes -CDS- que presenta el mayor soporte en las lecturas¹. Cualquiera de estos métodos se considera, en principio, igualmente efectivo. 

## 3. Estadísticas del ensamblaje

Usamos el código TrinityStats.pl para obtener las estadísticas básicas del ensamblaje:

`TrinityStats.pl Trinity.fasta > TrinityStatsALL.log` 

`TrinityStats.pl Trinity.longest.fasta > TrinityStatsLONGEST.log`  


## 4. Validación del ensamblaje y estimación de la abundancia

Los transcritos ensamblados pueden no representar correctamente las lecturas paired-end. En un ensamblaje de "buena" calidad, la mayoría de lecturas deben alinear contra el ensamblaje realizado, dado que la mayoría de lecturas se han usado para la construcción del mismo. Se tiene, por norma, un umbral mínimo del 80% de lecturas mapeadas contra el ensamblaje para poder considerarlo fiable. Como hemos eliminado las redundancias, en principio, una lectura no debería mapear varias veces (en varios contigs, dado que las isoformas de los transcritos comparten exones). Este paso puede realizarse con STAR o, en nuestro caso , BOWTIE2:

  -Creamos el index para bowtie2:  
```{bash}
bowtie2-build Trinity.longest2.fasta Trinity.longest2.fasta
````   
  -Lanzamos el alineamiento:      
```{bash}   
bowtie2 -p 10 -q --no-unal -k 20 -x Trinity.longest2.fasta -1 ../reads.ALL.prueba.left.fq.gz -2 ../reads.ALL.prueba.right.fq.gz  \ 2>align_stats.txt| samtools view -@10 -Sb -o bowtie2.bam
``` 

Este alineamiento puede realizarse de forma simultánea a la cuantificación de los transcritos (estimación de la abundancia), que incluye métricas como TPM (lo veremos luego). Este proceso, en conjunto, puede hacerse de dos aproximaciones distintas:

- Un proceso en dos pasos:   
   - Alinear las lecturas frente a los contig ensamblados mediante BOWTIE2, con lo que obtenemos un fichero BAM.   
   - Usar RSEM para obtener la estimación a partir del fichero BAM generado. 

- **Pseudo-alineamiento**: dado que el alineamiento de las lecturas es un proceso computacionalmente costoso, el pseudoalineamiento funciona como alternativa, ya que en vez de comparar nucleótido a nucleótido asocia las reads y los contigs en base a la similitud de los k-meros. Dentro de los pseudoalineadores tenemos **Kallisto** y **Salmon**. 

Dada la rapidez, el coste computacional, la facilidad de su uso y la eficacia que presenta, se recomienda el uso de pseudoalineadores¹. 

Voy a intentar hacer una validación rápida con Bowtie, aunque luego use los pseudoalineadores para hacer la estimación de la abundancia:

`perl bowtie_PE_separate_then_join.pl --target Trinity.fasta --seqType fq --left reads.ALL2.left.fq.gz --right reads.ALL2.right.fq.gz --aligner bowtie -- -p 2 --all --best --strata -m 300
`

### 4.1 Estimación de los transcritos con Kallisto    
Trinity posee scripts para automatizar el proceso, en base a una serie de comandos que el usuario puede modificar. Entre ellos, está el código **align_and_estimate_abundance.pl** (descripción de los comandos en https://github.com/trinityrnaseq/trinityrnaseq/wiki/Trinity-Transcript-Quantification). Recuerda que esto ahora lo hacemos con el unigen, no con Trinity.fasta completo.  En https://github.com/Coayala/npustulatus, lo hacen de una forma también sencilla:

#### 4.1.1 Creación del índice   
`kallisto index -i Trinity.idx Trinity.fasta`  

#### 4.1.2 Lanzamos Kallisto  
Hacemos esto para cada una de las muestras:

```{bash}
kallisto quant -i Trinity_kallisto_index -t 32 -b 500 -o kallisto_counts/controlCG control-CG-pool-1_S25.trim.R1.fastq	control-CG-pool-1_S25.trim.R2.fastq
````

#### 4.1.2.1 Creación de la matrix de expresión  

Dados los valores de expresión obtenidos para cada uno de los transcritos en cada muestra individual, los uniremos en una sola matriz de expresión que contenga los ID de los transcritos en las filas y los nombres de las muestras como columnas. En teoría deben hacerse dos matrices, una co los conteos (est_counts, estimated counts) y otra con los valores de expresión TPM normalizados usando el método TMM. 

Usaremos el script **abundance_estimates_to_matrix.pl** para ello:

```{bash}
perl /usr/lib/trinityrnaseq/util/abundance_estimates_to_matrix.pl --est_method kallisto --gene_trans_map Trinity.fasta.gene_trans_map --out_prefix kallisto --name_sample_by_basedir kallisto_quant/kallisto-control-cg-rep1/abundance.tsv kallisto_quant/kallisto-control-cg-rep2/abundance.tsv kallisto_quant/kallisto-control-cg-rep3/abundance.tsv kallisto_quant/kallisto-control-cg-rep4/abundance.tsv kallisto_quant/kallisto-G2r-CG-rep1/abundance.tsv kallisto_quant/kallisto-G2r-CG-rep4/abundance.tsv kallisto_quant/kallisto-G2r-CG-rep3/abundance.tsv kallisto_quant/kallisto-G2r-CG-rep2/abundance.tsv
```` 

Como salida, obtenemos múltiples ficheros con el prefijo 'kallisto', indicado en el comando. La salida del fichero que contiene los conteos, denominado `kallisto.isoform.counts.matrix` es:     

```{bash}
	kallisto-control-cg-rep2	kallisto-control-cg-rep3	kallisto-control-cg-rep4	kallisto-G2r-CG-rep1	kallisto-G2r-CG-rep4	kallisto-G2r-CG-rep3	kallisto-G2r-CG-rep2
TRINITY_DN21444_c3_g1_i1	0	0	1	2	3	0	0
TRINITY_DN14715_c0_g1_i1	0	16	0	24.3627	13	9.33352	10
TRINITY_DN29083_c0_g1_i1	1	0	0	3	3	2	0
TRINITY_DN17102_c0_g1_i2	0	16.458	26.0734	35.8284	28.9077	0	19.8541
TRINITY_DN10264_c0_g3_i1	1.80163	1.33328	0	4.95709	0	0	1.83695
TRINITY_DN26438_c0_g1_i1	0	0	0	0	0	0	0
TRINITY_DN38165_c0_g1_i1	1	0	1	0	0	0	0
TRINITY_DN1898_c0_g1_i1	11	3	5	9	3	6	5
TRINITY_DN46816_c0_g1_i1	12	2	19.403	43	18	9	13
TRINITY_DN15933_c0_g1_i3	0	1.49307	2.60509	0	0	2.62037	4.90296
TRINITY_DN78516_c0_g1_i1	3	0	2	1	0	0	1
```
Como vemos, está formada por valores int en su mayoría, que representan los números de fragmentos de RNA-Seq paired-end que se estiman que derivan de ese transcrito en cada una de las muestras. Aquellos valores que no son íntegros se deben a que hay reads que mapean varias veces (como por ejemplo en regiones de distintas isoformas). La matriz de conteos es la que usaremos para el **análisis de expresión diferencial**. 

Ahora, veamos la salida de la matriz de expresión de valores normalizados (lo tengo en mi escritorio local),'kallisto.isoform.TMM.EXPR.matrix':

```{bash}
	kallisto-control-cg-rep1	kallisto-control-cg-rep2	kallisto-control-cg-rep3	kallisto-control-cg-rep4	kallisto-G2r-CG-rep1	kallisto-G2r-CG-rep4	kallisto-G2r-CG-rep3	kallisto-G2r-CG-rep2
TRINITY_DN36380_c0_g1_i1	3.402	3.707	2.752	0.000	0.000	0.000	0.000	2.446
TRINITY_DN22194_c3_g6_i1	106.821	12.410	18.766	1.340	3.863	14.803	15.893	25.812
TRINITY_DN21012_c3_g10_i1	0.000	0.000	7.058	4.810	4.613	0.000	5.730	10.641
TRINITY_DN8099_c0_g1_i1	0.520	2.320	0.846	1.120	2.557	0.763	3.590	0.737
TRINITY_DN28129_c0_g1_i1	1.630	2.718	0.663	2.648	3.137	1.797	2.242	1.742
``` 


## 5. Control de calidad de las muestras y las réplicas biológicas
Una vez hecha la cuantificación de los transcritos, es un buen momento para examinar nuestros datos y asegurarnos de que las réplicas biológicas están correlacionadas, así como dilucidar relaciones entre nuestras muesras. Esto es importante hacerlo para no perjudicar los pasos de después, como es la expresión diferencial, a fin de detectar efecto batch, réplicas mal asignadas o fuertes outliers, por ejemplo (https://github.com/trinityrnaseq/trinityrnaseq/wiki/QC-Samples-and-Biological-Replicates). 

Trinity incluye, para este aspecto, el script **PtR**. Para ejecutarlo necesitamos la matriz de conteos y el samples.txt con la información de cada muestra. 

### 5.1 Comparación de réplicas biológicas en una condición  

```{bash}
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/PtR --matrix kallisto.isoform.counts.matrix --samples samples_described.txt --log2 --CPM --min_rowSums 10 --compare_replicates
``` 

PtR lleva a cabo una transformación de la matriz de conteos a conteos por millón (CPM) seguida de una transformación log2. Como salida, se obtiene un fichero pdf (en este caso un pdf para control y otro para caso, pero sería un pdf para cada grupo experimantal) con varias páginas que incluye diferentes plots:  

  - Histogramas que muestran la suma de fragmentos mapeados
<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Case_QC/Captura%20de%20pantalla%20de%202022-04-06%2019-10-50.png?raw=true" width="45%" height="45%">

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Control_QC/Captura%20de%20pantalla%20de%202022-04-06%2019-06-15.png?raw=true" width="45%" height="45%">

  - Comparación por parejas de los valores log(CPM) de las réplicas. En rojo, se muestran aquellas features significativas (>2fold). 

  - MA plots pairwise (eje X mean log(CPM), eje Y log-fold change:


  - Heatmap de correlación de Pearson

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Control_QC/Captura%20de%20pantalla%20de%202022-04-06%2019-06-34.png?raw=true" width="45%" height="45%">

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Case_QC/Captura%20de%20pantalla%20de%202022-04-06%2019-11-15.png?raw=true" width="45%" height="45%">


### 5.2 Comparación entre muestras de distintas condiciones  

```{bash}
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/PtR --matrix kallisto.isoform.counts.matrix --min_rowSums 10 -s samples_described.txt --log2 --CPM --sample_cor_matrix
```   
Se genera el siguiente heatmap "kallisto.isoform.count.matrix.minRow10.CPM.log2.sample_cor_matrix.pdf"

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Case_vs_control_acrossSamples.png" width="45%" height="45%">

Lo que deberíamos ver, es que las réplicas están más correlacionadas dentro de una misma muestra que entre muestras de distintas condiciones. También puede hacerse un análisis de componentes principales: PCA. 

```{bash}
cd Escritorio/TRINITY
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/PtR --matrix kallisto.isoform.counts.matrix --min_rowSums 10 -s samples_described.txt --log2 --CPM --center_rows --prin_comp 3
CMD: Rscript kallisto.isoform.counts.matrix.R

```  
<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/PCA.png" widht="45%" height="45%">

Como hemos indicado `prin_comp 3` aparecerán los 3 primeros componentes principales (PC1 vs PC2 y PC2 vs PC3). Como vemos, los casos y controles se encuentran **claramente separados**, por lo que en principio no debemos pensar que haya un efecto batch a tratar u outliers que eliminar del estudio. Por tanto, se procede al análisis de la expresión diferencial. 

## 6. Análisis de la expresión diferencial  
Lanzamos el script **run_DE_analysis.pl** que utiliza el paquete de Bioconductor **edgeR**:  

```{bash}
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/run_DE_analysis.pl 
--matrix kallisto.isoform.counts.matrix 
--method edgeR 
--samples_file samples_described.txt
```` 

**samples_described.txt** tiene este aspecto:  

```{bash}
control	kallisto-control-cg-rep1  
control	kallisto-control-cg-rep2
control	kallisto-control-cg-rep3
control	kallisto-control-cg-rep4	
case	kallisto-G2r-CG-rep1
case	kallisto-G2r-CG-rep4
case	kallisto-G2r-CG-rep3
case	kallisto-G2r-CG-rep2
```` 

Se habrá generado, automáticamente, MA y Volcano plots. Aquellos transcritos con un FDR <=0.05 se han considerado automáticamente significativos y se han coloreado de color rojo. En negro, los no significativos. Se encuentran en la carpeta generada automáticamente `edgeR.92055.dir`.  

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/MA_plot_kallisto_edgeR.png?raw=true" width="45%" height="45%">

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/Volcano_kallisto_edgeR.png?raw=true" width="45%" height="45%">

Entre los ficheros creados en el directorio encontramos el archivo de extensión DE_results, que ofrece varios valores para cada gen:

````{bash}
                               sampleA	sampleB	     logFC	             logCPM	               PValue	               FDR
TRINITY_DN21078_c4_g18_i1	case	control	-5.64969150351269	5.43823267730276	1.86385486201566e-30	8.05278493133868e-26
TRINITY_DN18183_c0_g1_i1	case	control	-5.21876142567301	5.79731977313921	1.6525564422785e-29	3.56993505443214e-25
TRINITY_DN14630_c0_g1_i1	case	control	-5.26446420286307	6.78847709061156	3.11054046792182e-25	4.47969669721874e-21
TRINITY_DN21382_c2_g3_i1	case	control	-5.11347670867001	4.47035852411879	1.77588889202168e-24	1.91818198949492e-20
TRINITY_DN21434_c4_g3_i1	case	control	-11.133164833143	6.23201445409772	2.5867551167879e-20	2.22819332215102e-16
TRINITY_DN22258_c7_g11_i1	case	control	-6.26883732024205	5.85420208524078	3.09435480451478e-20	2.22819332215102e-16

```` 
 - 1) **FDR**: indica si el gen está diferencialmente expresado o no (un umbral del 0.05 normalmente o, si se quiere ser más conservativo, 0.001).
  
 - 2) **logFC**: es la log2 transformada del FC entre dos condiciones (caso control)

 - 3) **logCPM**: es la log2 transformada normalizada del promedio de conteo de las reads en cada muestra

Además de tener en cuenta el valor típico de 0.05 de FDR, suele usarse como umbral un valor absoluto de logFC >=2 y/o un valor de logCPM alto (p.e. >1).

### 6.1 Extracción y clustering de los DET  

Los transcritos expresamente diferenciados se pueden extraer y generar **heatmaps**. Para hacer la clusterización de los DET puede lanzarse el script **analyze_diff_expr.pl**. 
  
```{bash}
cd edgeR.92055.dir
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/analyze_diff_expr.pl 
--matrix ../kallisto.isoform.TMM.EXPR.matrix -P 1e-3 -C 2
```` 

Los commandos son los usados por defecto proporcionados por el propio wiki de Trinity: P=FDR (P-value) establecido en 0.001, C=fold change establecido en 2². Esto genera varios outputs files con el prefijo diffExpr.P1e-3_C2. Los ficheros obtenidos son:  

```{bash}
 diffExpr.P0.001_C2.matrix.log2.dat : All features found DE in any of these pairwise comparisons\
                                      consolidated into a single expression matrix:
 
 diffExpr.P0.001_C2.matrix.log2.sample_cor.dat : A Pearson correlation matrix for pairwise sample comparisons \
                                                 based on this set of DE features.

 diffExpr.P0.001_C2.matrix.log2.sample_cor_matrix.pdf : clustered heatmap showing the above sample correlation matrix.

 diffExpr.P0.001_C2.matrix.log2.centered.genes_vs_samples_heatmap.pdf : clustered heatmap of DE genes vs. sample replicates.

```` 
El fichero cor_matrix contiene el mapa de correlación:  

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/cor_matrixDE.png" width="45%" height="45%">

Y el heatmap gene_vs_samples:

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/clustering_heatmap.png" width="45%" height="45%">

Se pueden extraer en clusters aquellos transcritos con un perfil de expresión similar y generar **dendogramas**:

```{bash}
cd edgeR.92055.dir
perl /usr/lib/trinityrnaseq/Analysis/DifferentialExpression/define_clusters_tree.pl --Ptree 60 -R edgeR.92055.dir/diffExpr.P1e-3_C2.matrix.RData
````  

Se ha escogido un 60% de su peso para la construcción del dendograma (buscar info). Esto crea un directorio que contiene los clusters de transcritos individuales, incluyendo un pdf que resume los valores de expresión para cada cluster (se crea un directorio a parte con varios ficheros, uno de ellos un pdf llamado 'my_cluster_plots.pdf'. 

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/dendogram.png" width="60%" height="60%">
 

## 7. Anotación funcional con Trinotate   

La anotación funcional de los unigenes consiste en asignar información biológica relevante a las regiones codificantes del genoma, lo que nos permite describir y clasificar el contenido del transcriptoma de nuestro organismo de estudio. Esta anotación funcional se basa en la búsqueda por homología con BLAST, a fin de buscar secuencias proteicas homólogas en una base de datos de referencia (en nuestro caso, **SwissProt**), y en la recolección de información biológica relevante en otras fuentes como GO, KEGG o Pfam.  Si estuviésemos trabajando con un organismo modelo, el BLAST+ se lanzaría contra el dataset de proteinas de referencia del propio organismo; como no es el caso, la búsqueda debe realizarse contra proteínas de especies próximas o, como hemos hecho, contra un dataset que contenga todas las proteínas conocidas, en nuestro caso, SwissProt (https://www.uniprot.org).  
  - El primer paso es identificar las regiones codificantes de proteinas mediante **Transdecoder**.  
  - 

<img src="https://github.com/PilarLF/TrabajoFinalMaster/blob/main/Imagenes/workflow1.png" width="50%" height="50%">  
Sacado de S2

### 7.1 Identifiación de ORFs: Transdecoder  
Trasndecoder permitirá identificar las ORFs presentes en las secuencias fasta de los transcritos. Para lanzar Transdecoder, se necesitan dos pasos:  
  - Identificar las ORFs  
`cd Trinotate
perl /usr/lib/transdecoder/TransDecoder.LongOrfs -t ../all_sequences/Trinity_bueno/Trinity.longest2.fasta`

La salida es un poco asin:  

```{bash}
total transcripts to examine: 123845
[123800/123845] = 99.96% done    CMD: touch Trinity.longest2.fasta.transdecoder_dir/__longorfs.ok
#################################
### Done preparing long ORFs.  ###
##################################

	Use file: Trinity.longest2.fasta.transdecoder_dir/longest_orfs.pep  for Pfam and/or BlastP searches to enable homology-based coding region identification.

	Then, run TransDecoder.Predict for your final coding region predictions.
```` 

Identificar qué ORFs son posibles regiones codificantes 

`perl /usr/lib/transdecoder/TransDecoder.Predict -t ../all_sequences/Trinity_bueno/Trinity.longest2.fasta`

Se habrá generado múltiples files:   
```{bash}
Trinity.fasta.transdecoder.bed
Trinity.fasta.transdecoder.cds
Trinity.fasta.transdecoder.gff3
Trinity.fasta.transdecoder.pep
Trinity.fasta.transdecoder_dir/
``` 
El fichero de más importancia es el `.pep`, que contiene las secuencias proteicas correspondientes a las regiones codificantes predichas en cada transcrito. 

```{bash}
cd trinotate
head Trinity.longest2.fasta.transdecoder.pep
>TRINITY_DN10007_c0_g1::TRINITY_DN10007_c0_g1_i1::g.11535::m.11535 TRINITY_DN10007_c0_g1::TRINITY_DN10007_c0_g1_i1::g.11535  ORF type:complete len:255 (+),score=85.53 TRINITY_DN10007_c0_g1_i1:150-914(+)
MEKRIELEKRGRNPDRILELNLDNCRSTSIVGLNDDFKNLESLSLINVGLTSLKGFPKLP
NLKKLELSDNRISGGLNLLHTSPKLTHLNLSGNKIKDLGTLEPLKEFKNLKNLDLFNNEA
TSIDNYREKVFHLIPSLKYLDGFDVEDKEAEDSELEDDEVNGNESEDEEGLEDEEDDDED
DEDLDEDDVGLDAVYKEHLEEESDGDEYEAEGVEDEDEDEDELVEEEEDGEEEDGVDEAA
PRGKKRKHEDGEGN*
>TRINITY_DN10007_c0_g2::TRINITY_DN10007_c0_g2_i1::g.16378::m.16378 TRINITY_DN10007_c0_g2::TRINITY_DN10007_c0_g2_i1::g.16378  ORF type:complete len:117 (-),score=4.81 TRINITY_DN10007_c0_g2_i1:350-700(-)
MVRCGWAGSRQGMPADRPYVRRTSRHQNCAGAGRGVARRLAPDAMSNATKRFFATIQIDQ
QTLTNTLASIFGIVVEAGRARSLMNSPTITKQVNIAGSTVLAHSVCKVREHHTTPT*
>TRINITY_DN10013_c0_g2::TRINITY_DN10013_c0_g2_i1::g.17713::m.17713 TRINITY_DN10013_c0_g2::TRINITY_DN10013_c0_g2_i1::g.17713  ORF type:5prime_partial len:249 (-),score=30.17 TRINITY_DN10013_c0_g2_i1:229-975(-)

````

### 7.2 Búsqueda de secuencias homólogas  
La anotación de los transcritos incluye la búsqueda por homología en la base de datos **SwissProt dtabase/UniProtKB** mediante **BLAST+**. Para ello, debemos descargar la base de datos `uniprot_sprot.pep.gz`:  

#### 7.2.1 Descarga de la base de datos  
Lanzamos el siguiente comando para realizar la descarga automáticamente (intrucciones seguidas por el github de trinotate https://github.com/Trinotate/Trinotate.github.io/blob/master/index.asciidoc):  
```{bash}
$TRINOTATE_HOME/admin/Build_Trinotate_Boilerplate_SQLite_db.pl  Trinotate
``` 

```{bash}
#Lanzado desde el servidor por cuestión de memoria consumida y tiempo de cómputo, inviable en mi pc.
cd Descargas/Trinotate-Trinotate-v3.2.2
blastx -query ../../Escritorio/TRINITY/Trinity.longest2.fasta -db uniprot_sprot.pep -num_threads 8 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 -out blastx.out 
blastp -query ../../Escritorio/TRINITY/Trinity.longest2.fasta.transdecoder.pep -db uniprot_sprot.pep -num_threads 8 -max_target_seqs 1 -outfmt 6 -evalue 1e-3 -out blastp.out 
```

-query es el input de nuestro transcriptoma (Trinity.fasta), -db es la base de datos de referencia, -evalue establece el umbral, -max_target_seqs informa del número de secuencias que desea obtenerse (1 para obtener como salida solo el mejor hit). También hemos indicado el número de CPU, pero es opcional.'outfmt 6' indica el formato tabular del fichero de salida. Los encabezados de las columnas son:  
```{bash}
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore  

   1.  qseqid      query or source (e.g., gene) sequence id

   2.  sseqid      subject  or target (e.g., reference genome) sequence id

   3.  pident      percentage of identical matches

   4.  length      alignment length (sequence overlap)

   5.  mismatch    number of mismatches

   6.  gapopen     number of gap openings

   7.  qstart      start of alignment in query

   8.  qend        end of alignment in query

   9.  sstart      start of alignment in subject

 10.  send        end of alignment in subject

 11.  evalue      expect value

 12.  bitscore    bit score
```   
En la página https://www.metagenomics.wiki/tools/blast/blastn-output-format-6 hay más información sobre los comandos.  
En https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7952955/pdf/BioProtoc-11-03-3912.pdf indican el uso del script "analyze_blastPlus_topHit_coverage.pl" de Trinity para obtener el **porcentaje de las mejores dianas de alineamiento**. Voy a probar a lanzarlo:  
```{bash}
./analyze_blastPlus_topHit_coverage.pl blastx.output Trinity.longest2.fasta uniprot_sprot.pep 
``` 
Me ha salido este error justo:  https://github.com/trinityrnaseq/trinityrnaseq/issues/105  

Solucionado:

```{bash}
./analyze_blastPlus_topHit_coverage.pl trinotate/blastx.out Trinity.longest2.fasta uniprot_sprot.pep 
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

```
analyze_blastPlus_topHit_coverage.pl: summarize the blast results, and check the how many full length proteins are covered in the assembly.

Usando nuestras secuencias codificantes de proteínas, podemos lanzar una búsqueda HMMER contra la base Pfam, e identificar dominios conservados que pueden ser indicativos de una determinada función. Nota* para que funcione, necesitamos tener el archivo Pfam-A.hmm y los archivos de extensión .h3* generados en los pasos de instalación y preparación de las bases de datos previos (el enlace con las directrices que seguí deben estar por aquí). Cuidado, aún usando 32 cores, tarda bastantes horas. 
 
```{bash}
cd Trinity/trinity_prueba2/trinity2/blast
hmmscan --cpu 32 --domtblout TrinotatePFAM.out Pfam-A.hmm 
 Trinity.fasta.transdecoder.pep
``` 

#### 7.2.2 Preparación de la anotación funcional con Trinotate  
Ver la wiki de Trinotate para info.  
Cargamos nuestro Trinotate.sqlite, que contiene las bases de datos eggNOG/GO/KEGG, PFAM, SwissProt asociado en un solo archivo. 

```{bash}
##Hecho desde el servidor
cd Trinity/trinity_prueba2/trinity2/blast
Trinotate Trinotate.sqlite init --gene_trans_map Trinity.fasta.gene_trans_map --transcript_fasta Trinity.longest2.fasta --transdecoder_pep Trinity.longest2.fasta.transdecoder.pep

#Load the various outputs generated earlier: 
Trinotate Trinotate.sqlite LOAD_swissprot_blastx blastx.out

Trinotate Trinotate.sqlite LOAD_swissprot_blastp blastp.out

Trinotate Trinotate.sqlite LOAD_pfam TrinotatePFAM.out

``` 

Generamos el Trinotate.xls final:

```{bash}
Trinotate Trinotate.sqlite report > Trinotate.xls
```
A continuación entra el turno de cargar el resto de datos y preparar Trinotate.web para poder ver los datos de forma interactiva. Yo he lanzado esto pero de momento me insulta:

```{bash}
 perl import_expression_and_DE_results.pl --sqlite Trinotate.sqlite --transcript_mode --samples_file samples_described.txt --count_matrix ../kallisto.isoform.counts.matrix  --fpkm_matrix ../kallisto.isoform.TMM.EXPR.matrix 

```
Aún así, se supone que los resultados de la anotación ya se encuentran en el excel, por lo que decido seguir con los pasos posteriores. 

```{bash}
#Lanzado desde mi ordenador: 
 perl ../../Descargas/Trinotate-Trinotate-v3.2.2/util/extract_GO_assignments_from_Trinotate_xls.pl --Trinotate_xls Trinotate.xls -G --include_ancestral_terms > go_annotations.txt
Total transcript entries: 123846
-leveraging columns for GO: [gene_ontology_BLASTX, gene_ontology_BLASTP, gene_ontology_Pfam]
-including ancestral terms in report.
-init GO_DAG
Found obo: /home/pilofer/Descargas/Trinotate-Trinotate-v3.2.2/util/../PerlLib/obo/go-basic.obo.gz
[99.32] processed.      

Done processing, writing output.

Finished.

```  
*Se ha generado el fichero con las anotaciones GO para cada transcript id. De esta forma, ahora tengo los términos go asociados a cada transcrito: 

```{bash}
cat edgeR.92055.dir/kallisto.isoform.counts.matrix.case_vs_control.edgeR.DE_results.P1e-3_C2.case-UP.subset | cut -f 1,3 > genes.lengths.txt

```*

Tras obtener las anotaciones GO para cada transcrito, se obtienen mediante un codigo de Trinity la **longitud** de cada transcrito: 
```{bash}
cd Escritorio/TRINITY
perl fasta_seq_length.pl Trinity.longest2.fasta > Trinity.seqLength
```
Este aspecto es necesario (para más info a la wiki de Trinotate o https://github.com/trinityrnaseq/BerlinTrinityWorkshop2017/wiki/functional_enrichment). El fichero generado tiene este aspecto:
```{bash}
#fasta_entry	length
TRINITY_DN22155_c1_g1_i2	29259
TRINITY_DN21581_c0_g1_i3	26802
TRINITY_DN20507_c1_g1_i6	25573
TRINITY_DN20078_c0_g1_i8	23694
```
De esta forma se puede lanzar GOseq de acuerdo a valores umbrales establecidos anteriormente:

Según https://rjegr.github.io/Transcriptomics/markdown/trinotate.html, hay un paquete de R, **trinotateR** que automatiza la visualización de los resultados de Trinotate.xls. 

***  
**Referencias**   

¹Raghavan, V., Kraft, L., Mesny, F., & Rigerte, L. (2022). A simple guide to de novo transcriptome assembly and annotation. Briefings in bioinformatics, 23(2), bbab563. https://doi.org/10.1093/bib/bbab563  

**Papers importantes**  
  - Pipelines generales 
 
Haas, B., Papanicolaou, A., Yassour, M. et al. De novo transcript sequence reconstruction from RNA-seq using the Trinity platform for reference generation and analysis. Nat Protoc 8, 1494–1512 (2013). https://doi.org/10.1038/nprot.2013.084

S2 Montero-Mendieta et al. (2017), A practical guide to build de-novo assemblies for single tissues of non-model or-
ganisms: the example of a Neotropical frog. PeerJ 5:e3702; DOI 10.7717/peerj.3702  

S1 Venket Raghavan, Louis Kraft, Fantin Mesny, Linda Rigerte, A simple guide to de novo transcriptome assembly and annotation, Briefings in Bioinformatics, Volume 23, Issue 2, March 2022, bbab563, https://doi.org/10.1093/bib/bbab563

  - DEG analysis

Ayala-Ortiz CO, Farriester JW, Pratt CJ, Goldkamp AK, Matts J, Hoback WW, et al. (2021) Effect of food source availability in the salivary
gland transcriptome of the unique burying beetle Nicrophorus pustulatus (Coleoptera: Silphidae). PLoS ONE 16(9): e0255660. https://doi.org/
10.1371/journal.pone.0255660  

Sureshan, S.C., Mohideen, H.S. & Ramya, M. Differential expression profiling of Oxycarenus laetus Kirby (Hemiptera: Lygaeidae) upon exposure to gossypol. Mol Biol Rep (2022). https://doi.org/10.1007/s11033-022-07322-3

**Web tutorials**

https://bioinformaticsdotca.github.io/rnaseq_2018_tutorial6   
https://github.com/trinityrnaseq/trinityrnaseq/wiki/Trinity-Differential-Expression   
https://github.com/Coayala/npustulatus  
https://southgreenplatform.github.io/trainings/ouaga-NGS/rnaseqPractice/#practice-5    
https://bioinformaticsworkbook.org/dataAnalysis/RNA-Seq/annotating-transcripts.html#gsc.tab=0

protocolo bien explicado: https://genpipes.readthedocs.io/en/latest/user_guide/pipelines/gp_rnaseq_denovo.html#pipeline-schema 

