This is a wiki to keep track of what I did to develop the medip-seq analysis scripts.

The scripts are based on the [glucose project](https://github.com/sidbdri/glucose_epigenetics). 

[This](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6625966/) paper helps me understand the sample setup for MeDip (Dip/Control/Input/IgG).


## 1. Sargasso 
Sargasso parameter test results can be found [here](https://github.com/sidbdri/glucose_epigenetics/wiki/medip-seq)
It seems that the 4 mismatches/10 mismatches gave the best results, thus we choose to use this for now.


## 2. Peak calling
- [MACS](https://github.com/taoliu/MACS)
- [ref1](https://hbctraining.github.io/Intro-to-ChIPseq/lessons/05_peak_calling_macs.html)
- [poisson dist](https://towardsdatascience.com/the-poisson-distribution-and-poisson-process-explained-4e2cb17d459)

## 3. Differential binding analysis

<details><summary> DIFFBIND </summary>

[DIFFBIND](https://bioconductor.org/packages/release/bioc/vignettes/DiffBind/inst/doc/DiffBind.pdf). I received a pervious used [script](https://github.com/sidbdri/glucose_epigenetics/tree/medip_seq/medipseq/meta_data/igmm_dipseqscripts) from igmm and developed our own script on top of the igmm script.

some [discussion](https://support.bioconductor.org/p/79725/) RE using EDGER or DESEQ2 in DIFFBIND

### General workflow (20CC vs 2CC mouse as exmaple)
- 1. Reading in the peaksets (MACS results)
![image](https://user-images.githubusercontent.com/3407502/65144319-054fef00-da0f-11e9-9e7f-748eff3f5067.png)

This shows how many peaks are in each peakset, as well as (in the first line) the total number of unique peaks after merging overlapping ones (11072). Default binding matrix of 6 samples by the 2999 sites that overlap in at least two of the samples.

![image](https://user-images.githubusercontent.com/3407502/65144405-392b1480-da0f-11e9-8f09-d7ca1584c877.png)

a correlation heatmap gives an initial clustering of the samples using the cross-correlations of each row of the binding matrix. Note the 2CC samples peaksets are more consistency across replicates than the 20CC samples. 

**Question: do we really want to use 20CC as a base condition?**

- 2. Counting reads

A new column has been added, called FRiP, which stands for Fraction of Reads in Peaks. This
is the proportion of reads for that sample that overlap a peak in the consensus peakset, and
can be used to indicate which samples show more enrichment overall.
![image](https://user-images.githubusercontent.com/3407502/65145537-b2c40200-da11-11e9-83a1-bd44d68f8f02.png)


We can also plot a new correlation heatmap based on the affinity scores.
![image](https://user-images.githubusercontent.com/3407502/65145693-09c9d700-da12-11e9-8044-b4bd69421d30.png)


- 3. Establishing a contrast

![image](https://user-images.githubusercontent.com/3407502/65145847-65946000-da12-11e9-9345-e522f5839f00.png)

- 4. Performing the differential analysis

23 of the 2999 sites are identified as being significantly differentially bound (DB) using the default threshold of FDR <= 0.05 by EDGER, while none DB found by DESEQ2. 
![image](https://user-images.githubusercontent.com/3407502/65146032-db98c700-da12-11e9-84c3-4dc6b7b8184b.png)

Using only the differentially bound sites (23 sites), samples are clustered better than using the 2999 sites.
![image](https://user-images.githubusercontent.com/3407502/65146424-ab9df380-da13-11e9-8859-151e6d9a032f.png)

- 5. Retrieving the differentially bound sites

The value columns show the mean read concentration over all the samples (the default calculation uses log2 normalized ChIP read counts with control read counts subtracted) and the mean concentration over the first (2CC) group and second (20CC) group. The Fold column shows the difference in mean concentrations between the two groups (Conc_2CC- Conc_20CC), with a positive value indicating increased binding affinity in the 2CC group and a negative value indicating increased binding affinity in the 20CC group. The final two columns give confidence measures for identifying these sites as differentially bound, with a raw p-value and a multiple-testing corrected FDR in the final column.
![image](https://user-images.githubusercontent.com/3407502/65146571-15b69880-da14-11e9-855a-ebc0f071de18.png)

- 6. Plotting functions

Other plotting functions can be found in the [DIFFBIND DOC](https://bioconductor.org/packages/release/bioc/vignettes/DiffBind/inst/doc/DiffBind.pdf)

MA plots are a useful way to visualize the effect of normalization on data, as well as seeing
which of the data points are being identified as differentially bound. Left using EDGER (non-normalized read count top) while right using DESEQ2. 
![image](https://user-images.githubusercontent.com/3407502/65148057-5b289500-da17-11e9-81d7-61e42e3324b7.png)

---
As a check, I use IGV to manually inspect the peak sites identified in chromosome 12.

```bash

mkdir -p ~/tmp/igv/glucose/
sambamba view -f bam -F 'ref_id==3' 2CC.1.mouse.bam > ~/tmp/igv/glucose/2CC.1.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 2CC.2.mouse.bam > ~/tmp/igv/glucose/2CC.2.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 2CC.3.mouse.bam > ~/tmp/igv/glucose/2CC.3.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 2CC.In.mouse.bam > ~/tmp/igv/glucose/2CC.In.mouse.ch12.bam &

sambamba view -f bam -F 'ref_id==3' 20CC.1.mouse.bam > ~/tmp/igv/glucose/20CC.1.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 20CC.2.mouse.bam > ~/tmp/igv/glucose/20CC.2.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 20CC.3.mouse.bam > ~/tmp/igv/glucose/20CC.3.mouse.ch12.bam &
sambamba view -f bam -F 'ref_id==3' 20CC.In.mouse.bam > ~/tmp/igv/glucose/20CC.In.mouse.ch12.bam &

wait 

sambamba index ~/tmp/igv/glucose/2CC.1.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/2CC.2.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/2CC.3.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/2CC.In.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/20CC.1.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/20CC.2.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/20CC.3.mouse.ch12.bam &
sambamba index ~/tmp/igv/glucose/20CC.In.mouse.ch12.bam &

````

- Check-1
```R
       seqnames              ranges strand |      Conc  Conc_2CC Conc_20CC      Fold   p-value       FDR
          <Rle>           <IRanges>  <Rle> | <numeric> <numeric> <numeric> <numeric> <numeric> <numeric>
   605       12   80207283-80207424      * |      3.13     -0.11      4.05     -4.16  3.45e-08  0.000103
```

![image](https://user-images.githubusercontent.com/3407502/65151138-654d9200-da1d-11e9-87b1-601dd03bb9e3.png)


- Check-2
```R
       seqnames              ranges strand |      Conc  Conc_2CC Conc_20CC      Fold   p-value       FDR
          <Rle>           <IRanges>  <Rle> | <numeric> <numeric> <numeric> <numeric> <numeric> <numeric>
   617       12   85470056-85470194      * |      3.03      0.39      3.91     -3.52  2.61e-07  0.000261
```

![image](https://user-images.githubusercontent.com/3407502/65151555-3be13600-da1e-11e9-8e55-a3693dc5799a.png)

![image](https://user-images.githubusercontent.com/3407502/65152942-cd51a780-da20-11e9-96c3-3e18c87a6ac7.png)


After Owen checked the peak calling result, the top-peak identified by MACS2 looks a bit suspicious.

-  We decided to implement some QC check on the peaksets. [ChIPQC](http://bioconductor.org/packages/release/bioc/html/ChIPQC.html) is mentioned in the DiffBind documentation, thus we proceed to try it out.

- We also want to look into the distribution of the reads, as Owen saw reads being assigned densely in very short region. We want to know how the reads are distributed along the genomes. 



</details>

<details><summary> MEDIPS </summary>

The script can be found [here](https://github.com/sidbdri/glucose_epigenetics/blob/medip_seq/medipseq/medips.R)

[MEDIPS](https://bioconductor.org/packages/release/bioc/vignettes/MEDIPS/inst/doc/MEDIPS.pdf) adresses the following aspects in the context of quantitative sequencing data analysis:
- calculating genome wide signal densities at a user specified resolution (counts, rpkm),
- calculating differential coverage comparing two groups of samples,
- estimating the reproducibility for obtaining full genome short read coverage profiles
(saturation analysis),
- correcting for copy number variations present in the genomic background of the samples
based on Input samples (if available),
- export of raw and normalized data as Wiggle files for visualization in common genome
browsers (e.g. the UCSC genome browser).

In addition, MEDIPS provides the following MeDIP/MBD-seq specific functionalities:

- analyzing the coverage of genome wide DNA sequence patterns (e.g. CpGs) by the
given short reads (or their mapping results, respectively),
- calculating a CpG enrichment factor as a quality control for MeDIP/MBD specific
immunoprecipitation,
- calculating genome wide sequence pattern densities (e.g. CpGs) at a user specified
resolution and export as wiggle track,
- plotting of calibration plots as a data quality check and for a visual inspection of the
dependency between local sequence pattern (e.g. CpG) densities and MeDIP/MBD
signals,
- normalization of MeDIP-seq data with respect to local sequence pattern (e.g. CpG)
densities (rms, relative methylation score).

MEDIPS starts where the mapping tools stop (BAM or BED files) and can be used for any
genome of interest. In case a genome of interest is not available as a BSgenome package
but the sequence of the genome is available, a custom BSgenome package can be generated,
please see the "How to forge a BSgenome data package" manual of the BSgenome package.




For the check_1 with DIFFBIND, MEDIPS did find the windows but finding did not survive multi-testing correction.

chr | start | stop | CF | X2CC.1.mouse.bam.counts | X2CC.2.mouse.bam.counts | X2CC.3.mouse.bam.counts | X20CC.1.mouse.bam.counts | X20CC.2.mouse.bam.counts | X20CC.3.mouse.bam.counts | X2CC.1.mouse.bam.rpkm | X2CC.2.mouse.bam.rpkm | X2CC.3.mouse.bam.rpkm | X20CC.1.mouse.bam.rpkm | X20CC.2.mouse.bam.rpkm | X20CC.3.mouse.bam.rpkm | X2CC.1.mouse.bam.rms | X2CC.2.mouse.bam.rms | X2CC.3.mouse.bam.rms | X20CC.1.mouse.bam.rms | X20CC.2.mouse.bam.rms | X20CC.3.mouse.bam.rms | X2CC.In.mouse.bam.counts | X20CC.In.mouse.bam.counts | X2CC.In.mouse.bam.rpkm | X20CC.In.mouse.bam.rpkm | MSets1.counts.mean | MSets1.rpkm.mean | MSets1.rms.mean | MSets2.counts.mean | MSets2.rpkm.mean | MSets2.rms.mean | edgeR.logFC | edgeR.logCPM | edgeR.p.value | edgeR.adj.p.value
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
12 | 80207001 | 80207200 | 1 | 1 | 1 | 1 | 2 | 6 | 2 | 68.50 | 53.56 | 73.26 | 95.01 | 225.02 | 118.64 | 0.72 | 0.69 | 0.73 | 0.75 | 0.84 | 0.74 | 5 | 0 | 241.90 | 0.00 | 1.0000000 | 65.10667 | 0.7133333 | 3.3333333 | 146.22333 | 0.7766667 | -1.4657056 | 6.541596 | 0.1460560 | 1
12 | 80207201 | 80207400 | 5 | 2 | 3 | 2 | 6 | 12 | 6 | 137.00 | 160.69 | 146.53 | 285.02 | 450.04 | 355.91 | 0.64 | 0.66 | 0.65 | 0.73 | 0.80 | 0.77 | 6 | 0 | 290.28 | 0.00 | 2.3333333 | 148.07333 | 0.6500000 | 8.0000000 | 363.65667 | 0.7666667 | -1.5634779 | 7.322547 | 0.0107032 | 1
12 | 80207401 | 80207600 | 2 | 2 | 3 | 2 | 6 | 12 | 6 | 137.00 | 160.69 | 146.53 | 285.02 | 450.04 | 355.91 | 0.73 | 0.76 | 0.75 | 0.82 | 0.87 | 0.83 | 5 | 0 | 241.90 | 0.00 | 2.3333333 | 148.07333 | 0.7466667 | 8.0000000 | 363.65667 | 0.8400000 | -1.5634779 | 7.322547 | 0.0107032 | 1



for check_2, MEDIPS did NOT agree with DIFFBIND.

chr | start | stop | CF | X2CC.1.mouse.bam.counts | X2CC.2.mouse.bam.counts | X2CC.3.mouse.bam.counts | X20CC.1.mouse.bam.counts | X20CC.2.mouse.bam.counts | X20CC.3.mouse.bam.counts | X2CC.1.mouse.bam.rpkm | X2CC.2.mouse.bam.rpkm | X2CC.3.mouse.bam.rpkm | X20CC.1.mouse.bam.rpkm | X20CC.2.mouse.bam.rpkm | X20CC.3.mouse.bam.rpkm | X2CC.1.mouse.bam.rms | X2CC.2.mouse.bam.rms | X2CC.3.mouse.bam.rms | X20CC.1.mouse.bam.rms | X20CC.2.mouse.bam.rms | X20CC.3.mouse.bam.rms | X2CC.In.mouse.bam.counts | X20CC.In.mouse.bam.counts | X2CC.In.mouse.bam.rpkm | X20CC.In.mouse.bam.rpkm | MSets1.counts.mean | MSets1.rpkm.mean | MSets1.rms.mean | MSets2.counts.mean | MSets2.rpkm.mean | MSets2.rms.mean | edgeR.logFC | edgeR.logCPM | edgeR.p.value | edgeR.adj.p.value
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
12 | 85470001 | 85470200 | 2 | 5 | 4 | 2 | 9 | 11 | 10 | 342.51 | 214.25 | 146.53 | 427.53 | 412.54 | 593.18 | 0.84 | 0.80 | 0.75 | 0.87 | 0.86 | 0.89 | 3 | 2 | 145.14 | 89.56 | 3.6666667 | 234.43000 | 0.7966667 | 10.0000000 | 477.75000 | 0.8733333 | -1.2541192 | 7.626250 | 0.01154917 | 1
12 | 85470201 | 85470400 | 5 | 4 | 4 | 2 | 6 | 8 | 4 | 274.01 | 214.25 | 146.53 | 285.02 | 300.03 | 237.27 | 0.71 | 0.69 | 0.65 | 0.73 | 0.75 | 0.73 | 0 | 2 | 0.00 | 89.56 | 3.3333333 | 211.59667 | 0.6833333 | 6.0000000 | 274.10667 | 0.7366667 | -0.6626231 | 7.219755 | 0.34509707 | 1

 
Note: The top 80th sig-window has a raw p-value of 0.01


After merging neighbouring significant windows, NONE of the two peak sets from DIFFBIND was found by MEDIPS.
</details>

---

RE peaksite/window detection:

- DIFFBIND have a 're-center/trim' process to defind the peaksite:

> Once a consensus peakset has been derived, DiffBind can use the
supplied sequence read files to count how many reads overlap each interval for each
unique sample. The peaks in the consensus peakset may be re-centered and trimmed
based on calculating their summits (point of greatest read overlap) in order to provide
more standardized peak intervals. The final result of counting is a binding affinity matrix
containing a (normalized) read count for each sample at every potential binding site.

- MEDIPS required an arbitrarily user-defined window size:

> The genome will be divided into adjacent windows of length X and all further calculations
(short read coverage, differential coverage between conditions etc.) will be applied to these
windows. There is no general recommendation for the window size, because different DNA
enrichment experiments can have different resolutions. Smaller window sizes may lose some
statistical power due to smaller sequencing counts per window. The choice of an appropriate
window size will depend on the available sequencing depth, the expected resolution of the
experiment, and on the memory and runtime requirements (the smaller the window size, the
higher the memory requirements and the bigger the result table).





---
We want to know the distribution of the reads along the genome, to make sure that it is NOT the case where 
most of the reads are in only a few regions.

We checked the 20PA as an example, which contains 15m(15255084) reads in total in the mapped bam file. The read
dist can be found [here](https://slack-files.com/TMVEWLGNN-FNR1HEBCH-33175268a5). Some column note:
__sbb__: sambmaba count for the region from the mapped bam file.
__sbbcum__: sambmaba count cumulative sum. 

The peak count is different to sambamba count, this is partly because the reads are expended to 300bp with a defined peak windows size set to 200. This will result in the reads being counted cross windows for multiple times, thus explain the "peak count > sambamba count". However, I FAIL to find out an explanation for the cases when "peak count < sambamba count".

Owen:
"So - while the first 15 or so regions take up ~1.5 million reads, the next 5000 only take up another ~0.75 million. I think this means that it's not the case that just a few regions are swallowing all the reads."

---
We decided to look into published MeDIP studies as a QC check of our data/scripts.

<del>
I did a search at [geo](https://www.ncbi.nlm.nih.gov/gds)
```bash
MeDIP[All Fields] AND "Mus musculus"[porgn] AND "published last year"[Filter] AND igG[All Fields]
```
There are not many MeDIP papers, and the earlier paper doesn't have the same experimental set up as ours, for example:
[this](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE79543) and [this](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71866) don't have the igG control.

I am going to exam data from [this](https://www.sciencedirect.com/science/article/pii/S1097276519302229) paper.
the data can be found [here](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105006), with the [SRR runner](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA414413)
```bash
GSM2813889	WT mouse ES cells 6mA DIP
GSM2813890	WT mouse ES cells control IgG DIP
GSM2835738	WT-input
GSM2835739	KO-input
GSM2835740	WT-IgG
GSM2835741	KO-IgG
GSM2835742	WT-Asxl1
GSM2835743	KO-Asxl1
GSM2835744	WT-BAP1
GSM2835745	KO-BAP1
GSM2835746	WT-H2AK119Ub
GSM2835747	KO-H2AK119Ub
GSM2835748	WT-O-NAcGlc
GSM2835749	KO-O-NAcGlc
GSM2868399	RNA-seq-WT1
GSM2868400	RNA-seq-WT2
GSM2868401	RNA-seq-KO1
GSM2868402	RNA-seq-KO2
GSM3473463	MPND_WT_ChIP
GSM3473464	MPND_KO_ChIP

```
</del>

As it is hard to find a published paper with Input and IgG samples, I take a look again in the igmm script. It seems that we only need either Input OR IgG as a control. The IgG is not used in either DiffBind nor MEDIPS package! It was used by MACS2 in the igmm script but the output is never used. 

It is suggested that we need either IgG or input, not both.  Some reference can be found [here(page 6)](https://biohpc.cornell.edu/lab/doc/CHIPseq_workshop_20160516_lecture1.pdf) and [the graph here](https://link.springer.com/protocol/10.1007/978-1-4939-2754-8_6). 

[This](https://www.nature.com/articles/ni.2117) review paper seems to suggest Input is a better control than IgG, which is also discussed [here](https://www.biostars.org/p/15817/).

Base on the above, I gave up trying to find a paper with data contains both Input and IgG. 


We decided to proceed with [this paper](https://academic.oup.com/cercor/article/27/8/4166/3746073). The data is accessible [here](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90509).

The key observations from the paper to check:
- In this study we depolarized mature hippocampal neurons in vitro using KCl and revealed increased release not only of brain-derived neurotrophic factor (BDNF) but also of transforming growth factor beta (TGFB).
- Neuronal activity together with BDNF and TGFB controls transcription of DNA modifying enzymes specifically members of the DNA-damage-inducible (Gadd) family, Gadd45a, Gadd45b, and Gadd45g.
- MeDIP followed by massive parallel sequencing and transcriptome analyses revealed less DNA methylation upon KCl treatment.
- Psychiatric disorder-related genes, namely Tshz1, Foxn3, Jarid2, Per1, Map3k5, and Arc are transcriptionally activated and demethylated upon neuronal activation.

Check the test start from:
>KCl treatment led to changes in express

Oh nooo....
> Together these data indicated that depolarization did not change DNA methylation on a large-scale at CpG islands.

It seems that they used nontreated_vs_Input and found 1944 differentially methylated genomic regions. Then they use KCL_vs_Input and found that 89.7% of the 1944 differentially methylated loci had decreased methylation levels. They did not observe any obvious 'peak' when doing nontreated_vs_Input VS KLC_vs_Input.