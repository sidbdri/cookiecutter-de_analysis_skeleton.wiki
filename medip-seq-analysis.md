This is a wiki to keep track of what I did to develop the medip-seq analysis scripts.

The scripts are based on the [glucose project](https://github.com/sidbdri/glucose_epigenetics). 

[This](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6625966/) paper helps me understand the sample setup for MeDip (Dip/Control/Input/IgG).


## 1. Sargasso 
Sargasso parameter test results can be found [here](https://github.com/sidbdri/glucose_epigenetics/wiki/medip-seq)
It seems that the 4 mismatches/10 mismatches gave the best results, thus we choose to use this for now.


## 2. Peak calling

<details><summary> MACS2 </summary>

[MACS](https://github.com/taoliu/MACS) can be found here.

The following MACS description is base on [this](https://hbctraining.github.io/Intro-to-ChIPseq/lessons/05_peak_calling_macs.html) post, also reference of [poisson dist](https://towardsdatascience.com/the-poisson-distribution-and-poisson-process-explained-4e2cb17d459). 

- Workflow:

![image](https://user-images.githubusercontent.com/3407502/67945169-2858eb80-fbd6-11e9-8576-c90dae00c357.png)

- [Fragment size (d):](https://journals.plos.org/plosone/article/figures?id=10.1371/journal.pone.0011471)

![image](https://user-images.githubusercontent.com/3407502/67946747-e631a900-fbd9-11e9-999e-70888c153bbe.png)


-  broad peaks or broad domains (i.e. histone modifications that cover entire gene bodies) or narrow peaks (i.e. a transcription factor binding). Narrow peaks are easier to detect as we are looking for regions that have higher amplitude and are easier to distinguish from the background, compared to broad or dispersed marks. There are also ‘mixed’ binding profiles which can be hard for algorithms to discern. An example of this is the binding properties of PolII, which binds at promotor and across the length of the gene resulting in mixed signals (narrow and broad).

- MACS workflow:

![image](https://user-images.githubusercontent.com/3407502/67945617-4115d100-fbd7-11e9-8ef9-4f275dd8e897.png)

 - Removing redundancy(reads with the same coordination and the same strand)

   - Why worry about duplicates?

Reads with the same start position are considered duplicates. These duplicates can arise from experimental artefacts, but can also contribute to genuine ChIP-signal.

   - The bad kind of duplicates: 

If initial starting material is low this can lead to overamplification of this material before sequencing. Any biases in PCR will compound this problem and can lead to artificially enriched regions. Also blacklisted (repeat) regions with ultra high signal will also be high in duplicates. Masking these regions prior to analysis can help remove this problem.

   - The good kind of duplicates: 

You can expect some biological duplicates with ChIP-seq since you are only sequencing a small part of the genome. This number can increase if your depth of coverage is excessive or if your protein only binds to few sites. If there are a good proportion of biological dupicates, removal can lead to an underestimation of the ChIP signal.

   - The take-home:

     - Consider your enrichment efficiency and sequencing depth. Try to discriminate via genome browser of your non-deduplicated data. Bona fide peaks will have multiple overlapping reads with offsets, while samples with only PCR duplicates will stack up perfectly without offsets. A possible solution to distinguishing biological duplicate from PCR artifact would be to include UMIs into your experimental setup.
     - Retain duplicates for differential binding analysis.
     - If you are expecting binding in repetitive regions, use paired-end sequencing and keep duplicates.
     - Otherwise, best practice is to remove duplicates prior to peak calling.

- Modelling the shift size

![image](https://user-images.githubusercontent.com/3407502/67953522-319e8400-fbe7-11e9-81d4-8fcafaca3aa2.png)

MACS randomly samples 1,000 of these high-quality peaks (regions with tags more than m-fold enriched relative to a random tag genome distribution), separates their positive and negative strand tags, and aligns them by the midpoint between their centres. The distance between the modes of the two peaks in the alignment is defined as 'd' and represents the estimated fragment length. MACS shifts all the tags by d/2 toward the 3’ ends to the most likely protein-DNA interaction sites. These shift all the reads in a region toward the centre by d/2.

- Scaling libraries

For experiments in which sequence depth differs between input and treatment samples, MACS linearly scales the total control tag count to be the same as the total ChIP tag count. The default behaviour is for the larger sample to be scaled down.

- Effective genome length

![image](https://user-images.githubusercontent.com/3407502/67953937-f81a4880-fbe7-11e9-9308-1a0436512bf1.png)

To calculate λBG from tag count, MAC2 requires the effective genome size or the size of the genome that is mappable. Mappability is related to the uniqueness of the k-mers at a particular position the genome. Low-complexity and repetitive regions have low uniqueness, which means low mappability. Therefore we need to provide the effective genome length to correct for the loss of true signals in low-mappable regions.

- Peak detection

After MACS shifts every tag by d/2, it then slides across the genome using a window size of 2d to find candidate peaks. The tag distribution along the genome can be modeled by a Poisson distribution. The Poisson is a one parameter model, where the parameter λ is the expected number of reads in that window.

![image](https://user-images.githubusercontent.com/3407502/67942830-a619f880-fbd0-11e9-9173-a8ca097e37cb.png)

Instead of using a uniform λ estimated from the whole genome, MACS uses a dynamic parameter, λlocal, defined for each candidate peak. The lambda parameter is estimated from the control sample and is deduced by taking the maximum value across various window sizes: λlocal = max(λBG, λ1k, λ5k, λ10k). **For this reason, it is not always obvious to interpret the fold change when looking in IGV on a particular region.**

Overlapping enriched peaks are merged, and each tag position is extended ‘d’ bases from its center. The location in the peak with the highest fragment pileup, hereafter referred to as the summit, is predicted as the precise binding location. The ratio between the ChIP-seq tag count and λlocal is reported as the fold enrichment.

A region is considered to have a significant tag enrichment if the p-value < 10e-5 (this can be changed from the default). This is a Poisson distribution p-value based on λ.

For example, if the λ=10 (blue line above), and we observed 15 reads in this windows, then 
ℙ(X>=15)=1-(ℙ(X=0)+ℙ(X=1)+ ... + ℙ(X=15))
```R
> 1-sum(dpois(0:15,lambda=10))
[1] 0.0487404
```

- Estimation of false discovery rate



</details>




## 3. Differential binding analysis

<details><summary> DIFFBIND </summary>

[DIFFBIND](https://bioconductor.org/packages/release/bioc/vignettes/DiffBind/inst/doc/DiffBind.pdf). I received a pervious used [script](https://github.com/sidbdri/glucose_epigenetics/tree/medip_seq/medipseq/meta_data/igmm_dipseqscripts) from igmm and developed our own script on top of the igmm script.

some [discussion](https://support.bioconductor.org/p/79725/) RE using EDGER or DESEQ2 in DIFFBIND

### General workflow (20CC vs 2CC mouse as exmaple)
- read peak
- between sample, merge overlapping reads to consensus peaksets
- re-count the number of reads fall into consensus peaksets
- add contrast of samples (conditions, wild-types)
- differential analysis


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

<details><summary>RE peaksite/window detection:</summary>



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

</details>




---

<details><summary>exam published data</summary>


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

<del>
Check the test start from:
>KCl treatment led to changes in express

Oh nooo....
> Together these data indicated that depolarization did not change DNA methylation on a large-scale at CpG islands.

It seems that they used nontreated_vs_Input and found 1944 differentially methylated genomic regions. Then they use KCL_vs_Input and found that 89.7% of the 1944 differentially methylated loci had decreased methylation levels. They did not observe any obvious 'peak' when doing nontreated_vs_Input VS KLC_vs_Input.
</del>


---

### We want to figure out how DiffBind workout the count matrix for Deseq2

```R
#read peak
#between sample, merge overlapping reads to consensus peaksets
#re-count the number of reads fall into consensus peaksets
#add contrast of samples (conditions, wild-types)
#differential analysis
> DBdata <- dba(sampleSheet=sample_data)
KCL_1    KLC 1 macs
KCL_2    KLC 2 macs
KCL_3    KLC 3 macs
Untreated_1    Untreated 1 macs
Untreated_2    Untreated 2 macs
Untreated_3    Untreated 3 macs
> DBdata
#This shows the number of peaks identified by MACS2
6 Samples, 142800 sites in matrix (189729 total):
           ID Treatment Replicate Caller Intervals
1       KCL_1       KLC         1   macs    126656
2       KCL_2       KLC         2   macs    103086
3       KCL_3       KLC         3   macs     67795
4 Untreated_1 Untreated         1   macs    134986
5 Untreated_2 Untreated         2   macs    131998
6 Untreated_3 Untreated         3   macs    128671
> DBdata$peaks[[1]] %>% head
  X1 X3026860 X3027250   X5.60089
1  1  3031360  3031756 0.06182934
2  1  3052613  3053271 0.13878511
3  1  3147636  3148340 0.05383925
4  1  3150761  3151298 0.14141157
5  1  3155895  3156217 0.11081274
6  1  3264081  3264348 0.06049781

This corresponds to the macs2 output file as below. The 7th column of the output file(p-value) 
is normalized by max (pv.normalize function in diffbind: res <- peaks[, pCol]/max(peaks[, pCol]) )
 as in the 3rd column in the above table. The wired header line of the above is due to a 
hardcode __header__ parameter in the pv.macs function, which read the first peak as the header.

pv.macs = function(fn){
    data = read.table(fn,blank.lines.skip=T,header=T)
    res  = pv.peaksort(data)
    return(res)
}

(glucose_epigenetics) xinhe@sidbdri ➜  peakcalling git:(master) ✗ head MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peaks.broadPeak
1	3026860	3027250	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_1	69	.	5.60089	9.04016	6.99878
1	3031360	3031756	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_2	53	.	4.78046	7.31870	5.37164
1	3052613	3053271	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_3	227	.	10.73045	25.15852	22.75446
1	3147636	3148340	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_4	47	.	4.16269	6.61600	4.71601
1	3150761	3151298	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_5	240	.	10.93352	26.45856	24.00992
1	3155895	3156217	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_6	150	.	8.56771	17.36506	15.01696
1	3264081	3264348	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_7	55	.	4.67751	7.47025	5.50896
1	3274143	3274747	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_8	113	.	7.07449	13.52404	11.34062
1	3275671	3276296	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_9	144	.	8.29821	16.76602	14.46562
1	3278816	3279081	MeDIP_Hippocampal_neurons_4h_KCL_rep1_CTR_peak_10	65	.	5.47590	8.55227	6.50553
```

Not much correlation between samples, they are using different peaks from MACS2.

![image](https://user-images.githubusercontent.com/3407502/67967373-69b0c180-fbfd-11e9-8e6a-20649f0b4fd8.png)

```R
# Merge peak is created SOMEHOW.
> DBdata$merged %>% head
     CHR   START     END
[1,]   1 3031290 3031756
[2,]   1 3052607 3053306
[3,]   1 3147636 3148361
[4,]   1 3150761 3151315
[5,]   1 3155877 3156217
[6,]   1 3264079 3264383

# A called matrix indicates if there is a peak(row) in the sample(column) that overlap with the merged peak
> DBdata_nocount$called %>% head
     [,1] [,2] [,3] [,4] [,5] [,6]
[1,]    1    0    0    1    1    1
[2,]    0    0    0    0    0    1
[3,]    1    1    0    1    1    1
[4,]    1    1    1    1    1    1
[5,]    1    1    1    1    1    1
[6,]    1    1    1    1    1    1

# By default, only merged peaks supported by more than 2 samples are kept.

# This is the merged peak and the normalized(by max) score(macs p-value) of each sample.
# The 0 indicated that the peak does not exist in that sample.
> DBdata_nocount$binding %>% head
  CHR   START     END      KCL_1      KCL_2      KCL_3 Untreated_1 Untreated_2 Untreated_3
1   1 3031290 3031756 0.06182934 0.00000000 0.00000000  0.06002767  0.07340407  0.06230756
2   1 3052607 3053306 0.13878511 0.15651084 0.00000000  0.15004356  0.13537356  0.17695826
3   1 3147636 3148361 0.05383925 0.05908390 0.06564515  0.07669661  0.05969291  0.06740376
4   1 3150761 3151315 0.14141157 0.15807191 0.13752608  0.13471454  0.14661812  0.20380860
5   1 3155877 3156217 0.11081274 0.09592368 0.10018963  0.07852128  0.12243631  0.13399601
6   1 3264079 3264383 0.06049781 0.00000000 0.00000000  0.06789532  0.00000000  0.09255426

```

[The](https://www.biostars.org/p/91002/) default peak score for macs peaks is the "=-10*LOG10(pvalue)" value. It is normalised to a 0..1 scale by dividing the scores by the maximum score (so the max score gets a value of 1).


```R
# after running dba.count(DBdata)
# the score is by default 
# DBA_SCORE_TMM_MINUS_FULL	
# TMM normalized (using edgeR), using ChIP read counts minus Control read counts and Full Library size
> DBdata$binding%>%head
  CHR   START     END      KCL_1      KCL_2      KCL_3 Untreated_1 Untreated_2 Untreated_3
1   1 3031290 3031756  40.506705  60.506460  40.905218  39.3700527  67.5619671   53.899294
2   1 3052607 3053306 134.684795 208.057300 146.090066 167.0826629 183.2502669  142.982850
3   1 3147636 3148361  55.696720  59.444943  75.966834  71.0581440  49.9773455   64.379713
4   1 3150761 3151315 132.659460 134.812638 132.941960 145.9572687 115.6882998  144.480053
5   1 3155877 3156217  56.709387  35.030056  29.218013  33.6085816  53.6793711   52.402092
6   1 3264079 3264383   1.012668   1.061517   1.460901   0.9602452   0.9255064    2.245804

> DBdata_nocount$binding%>%head
  CHR   START     END      KCL_1      KCL_2      KCL_3 Untreated_1 Untreated_2 Untreated_3
1   1 3031290 3031756 0.06182934 0.00000000 0.00000000  0.06002767  0.07340407  0.06230756
2   1 3052607 3053306 0.13878511 0.15651084 0.00000000  0.15004356  0.13537356  0.17695826
3   1 3147636 3148361 0.05383925 0.05908390 0.06564515  0.07669661  0.05969291  0.06740376
4   1 3150761 3151315 0.14141157 0.15807191 0.13752608  0.13471454  0.14661812  0.20380860
5   1 3155877 3156217 0.11081274 0.09592368 0.10018963  0.07852128  0.12243631  0.13399601
6   1 3264079 3264383 0.06049781 0.00000000 0.00000000  0.06789532  0.00000000  0.09255426

>DBdata$peak[[1]] %>% head
  Chr   Start     End      Score     RPKM Reads     cRPKM cReads
1   1 3031290 3031756  40.506705 2.713609    52 0.6232741     12
2   1 3052607 3053306 134.684795 5.844696   168 1.2049966     35
3   1 3147636 3148361  55.696720 3.287137    98 1.4422133     43
4   1 3150761 3151315 132.659460 6.364848   145 0.5766973     14
5   1 3155877 3156217  56.709387 5.006669    70 0.9396774     14
6   1 3264079 3264383   1.012668 1.679869    21 2.3407633     30

> DBdata_nocount$peak[[1]] %>% head
  X1 X3026860 X3027250   X5.60089
1  1  3031360  3031756 0.06182934
2  1  3052613  3053271 0.13878511
3  1  3147636  3148340 0.05383925
4  1  3150761  3151298 0.14141157
5  1  3155895  3156217 0.11081274
6  1  3264081  3264348 0.06049781

```

```R
# This is the count matrix used to input deseq
  KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3
1    40    57    28          41          73          72
2   133   196   100         174         198         191
3    55    56    52          74          54          86
4   131   127    91         152         125         193
5    56    33    20          35          58          70
6     1     1     1           1           1           3

# The count is the Reads-cReads
>DBdata$peak[[1]] %>% head
  Chr   Start     End      Score     RPKM Reads     cRPKM cReads
1   1 3031290 3031756  40.506705 2.713609    52 0.6232741     12
2   1 3052607 3053306 134.684795 5.844696   168 1.2049966     35
3   1 3147636 3148361  55.696720 3.287137    98 1.4422133     43
4   1 3150761 3151315 132.659460 6.364848   145 0.5766973     14
5   1 3155877 3156217  56.709387 5.006669    70 0.9396774     14
6   1 3264079 3264383   1.012668 1.679869    21 2.3407633     30

```
We need to find out the consensus peak count matrix first. 

```R
# This is the count matrix used by deseq2
> (count_matrix <- lapply(1:length(DBdata.count$peaks),function(x){
  n=DBdata.count$class %>% colnames() %>% extract(x)
  col<-c('Chr','Start','End',n)
  DBdata.count$peaks[[x]] %>% as.data.frame() %>% dplyr::mutate(!!n:=ifelse(Reads-cReads>0,Reads-cReads,1)) %>% 
    dplyr::select(!!!col,!!str_c('Reads_',n):=Reads,!!str_c('cReads_',n):=cReads)
}) %>% reduce(left_join) %>% dplyr::select(Chr,Start,End,starts_with('K'),starts_with('U'),everything()) ) %>% head

  Chr   Start     End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1
1   1 3031290 3031756    40    57    28          41          73          72          52           12
2   1 3052607 3053306   133   196   100         174         198         191         168           35
3   1 3147636 3148361    55    56    52          74          54          86          98           43
4   1 3150761 3151315   131   127    91         152         125         193         145           14
5   1 3155877 3156217    56    33    20          35          58          70          70           14
6   1 3264079 3264383     1     1     1           1           1           3          21           30
  Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2
1          71           14          42           14                54                 13                86
2         236           40         139           39               212                 38               236
3         106           50         101           49               121                 47               101
4         143           16         106           15               167                 15               140
5          49           16          35           15                50                 15                73
6          30           34          23           33                30                 32                19
  cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
1                 13                90                 18
2                 38               242                 51
3                 47               149                 63
4                 15               213                 20
5                 15                90                 20
6                 32                46                 43

```

DiffBind use a C function 'croi_count_reads' to read in the count. I am able to re-create the count with bedtool. The number MORE OR LESS the same but I cannot explain the slightly different(a few reads difference).

```R
Browse[7]> head(counts,100)
  [1]  52 168  98 145  70  21 270 238  49 149 122  86   4 139  20   2  59 225  74  16 564  62  19  49   8  15
 [27]  17  18  11  12   6  34  92  10  37  18 171  92  18  70  10   6  13  33  44  63  28 113  63 130  97   7
 [53]  32  88 156  38  52  58  66 121   4 105  63  45  11 108  11  58  50  71  54  41  46  91 668 214  69 241
 [79]  59  16  24 142  85  31  25  17  51  87 301 181  72  19  31  60  30  75  83   8  19  22

Browse[7]> intervals %>% head
  CHR   START     END
1   1 3031290 3031756
2   1 3052607 3053306
3   1 3147636 3148361
4   1 3150761 3151315
5   1 3155877 3156217
6   1 3264079 3264383

(glucose_epigenetics) xinhe@sidbdri ➜  peakcalling git:(master) ✗sambamba view -f bam -F 'mapping_quality >= 15 ' MeDIP_Hippocampal_neurons_4h_KCL_rep1.sorted.bam 1:3000000-4000000 > test.bam

(glucose_epigenetics) xinhe@sidbdri ➜  peakcalling git:(master) ✗ cat <<EOT > region.bed
1	3031290	3031756
1	3052607	3053306
1	3147636	3148361
1	3150761	3151315
1	3155877	3156217
1	3264079	3264383
EOT

(glucose_epigenetics) xinhe@sidbdri ➜  peakcalling git:(master) ✗ bedtools coverage -a region.bed -b test.bam
1	3031290	3031756	51	325	466	0.6974249
1	3052607	3053306	168	685	699	0.9799714
1	3147636	3148361	98	663	725	0.9144828
1	3150761	3151315	118	549	554	0.9909747
1	3155877	3156217	68	251	340	0.7382353
1	3264079	3264383	20	304	304	1.0000000

```


Going to check if we can identify DB around the below genes:

![image](https://user-images.githubusercontent.com/3407502/67478610-495c9200-f654-11e9-8a3f-8105e756e5d6.png)

```R

target<-list(Map3k5=c(10,20016388,20016782),
             Arc=c(15,74680375,74680760),
             Per1=c(11,69104453,69104945),
             Jarid2=c(13,44925494,44926014),
             Fixb3=c(12,99322581,99322939),
             Tsgz1=c(18,84028935,84029299)
)

target %>% lapply(function(x){
  count_matrix %>% as.data.frame %>% 
    dplyr::filter(Chr==as.character(x[1])) %>%  
    dplyr::filter(Start>x[2]-1000) %>% 
    dplyr::filter(End<x[3]+1000)
})


$Map3k5
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   10 20016435 20016831    24    13    32          33          55          48          35           11          25           12          44           12                44                 11	             66                 11                63                 15
  
$Arc
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   15 74680463 74680916    16    27     9          21          14          25          31           15          45           18          26           17                38                 17	             30                 16                47                 22
  
$Per1
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   11 69104453 69104846    17    25    22          25          28          38          23            6          32            7          29            7                31                  6	             34                  6                46                  8
  
$Jarid2
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   13 44925548 44926063    38    53    33          65          68          77          43            5          58            5          38            5                70                  5	             73                  5                84                  7
  
$Fixb3
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   12 99322168 99322996    21    36    30          37          39          57          30            9          46           10          40           10                46                  9	             48                  9                70                 13
  
$Tsgz1
  Chr    Start      End KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
   18 84028800 84029484     2     8     8          23          14          17          10            8          17            9          17            9                31                  8	             22                  8                28                 11
  
                 
```

```R

names(target) %>% lapply(function(x){
  res$KCL_vs_CTR$result_deseq2 %>% as.data.frame %>% 
    dplyr::filter(seqnames==str_c('chr',target[[x]][1])) %>%  
    dplyr::filter(start>target[[x]][2]-1000) %>% 
    dplyr::filter(end<target[[x]][3]+1000) %>% 
    mutate(GENE_FROM_PAPER=x) %>% dplyr::select(GENE_FROM_PAPER,everything())
}) %>% purrr::reduce(rbind)

  GENE_FROM_PAPER seqnames    start      end width strand Conc Conc_KLC Conc_Untreated  Fold p.value   FDR  peak            feature start_position end_position feature_strand insideFeature
1          Map3k5    chr10 20016435 20016831   397      * 4.90     4.41           5.26 -0.85  0.0279 0.951 10421 ENSMUSG00000071369       19934472     20142753              +        inside
2             Arc    chr15 74680463 74680916   454      * 4.02     3.98           4.05 -0.07  0.8850 0.987 47154 ENSMUSG00000022602       74669083     74672570              -      upstream
3            Per1    chr11 69104453 69104846   394      * 4.48     4.28           4.65 -0.37  0.3330 0.951 20876 ENSMUSG00000020893       69095217     69109960              +        inside
4          Jarid2    chr13 44925548 44926063   516      * 5.60     5.24           5.88 -0.64  0.0269 0.951 33388 ENSMUSG00000057531       44922079     45002096              -        inside
5           Fixb3    chr12 99322168 99322996   829      * 4.98     4.72           5.20 -0.48  0.1540 0.951 29667 ENSMUSG00000033731       99341154     99361827              +      upstream
6           Tsgz1    chr18 84028800 84029484   685      * 3.37     2.42           3.94 -1.52  0.0168 0.951 65878 ENSMUSG00000046982       84011627     84086404              -        inside
  distancetoFeature shortestDistance fromOverlappingOrNearest external_gene_name                                                                          description
1             81963            81963          NearestLocation             Map3k5 mitogen-activated protein kinase kinase kinase 5 [Source:MGI Symbol;Acc:MGI:1346876]
2             -7893             7893          NearestLocation                Arc activity regulated cytoskeletal-associated protein [Source:MGI Symbol;Acc:MGI:88067]
3              9236             5114          NearestLocation               Per1                         period circadian clock 1 [Source:MGI Symbol;Acc:MGI:1098283]
4             76548             3469          NearestLocation             Dtnbp1                   dystrobrevin binding protein 1 [Source:MGI Symbol;Acc:MGI:2137586]
5            -18986            18158          NearestLocation      3300002A11Rik                       RIKEN cDNA 3300002A11 gene [Source:MGI Symbol;Acc:MGI:1919073]
6             57604            17173          NearestLocation              Tshz1             teashirt zinc finger family member 1 [Source:MGI Symbol;Acc:MGI:1346031]

```

To check the top deseq results:
```R
> (tb <- res$KCL_vs_CTR$result_deseq2 %>% as.data.frame %>% 
+   tibble::rownames_to_column('id') %>% 
+   tidyr::separate(col='id',into=c('id','tmp'),sep='\\.') %>% 
+   mutate(id=sub(pattern='X',replacement = '',x = id)) %>% 
+   left_join(.,count_matrix %>% tibble::rownames_to_column('id'),by=c('id'='id')) ) %>% head(5)
      id                tmp seqnames     start       end width strand Conc Conc_KLC Conc_Untreated  Fold  p.value      FDR   peak
1  23982 ENSMUSG00000086752    chr11 111855387 111856874  1488      * 5.19     6.14           1.34  4.80 4.55e-17 5.36e-12  23982
2  90945 ENSMUSG00000038330     chr4  88631163  88631812   650      * 4.77    -0.12           5.74 -5.86 8.49e-11 5.00e-06  90945
3 136994 ENSMUSG00000095467     chr9 115399724 115400479   756      * 4.52     1.81           5.41 -3.60 2.75e-10 1.08e-05 136994
4  54156 ENSMUSG00000002489    chr16  89904658  89905551   894      * 4.56     2.77           5.34 -2.57 9.80e-08 2.89e-03  54156
5  87731 ENSMUSG00000028214     chr4  11698081  11699600  1520      * 3.76     0.58           4.68 -4.10 3.50e-07 8.26e-03  87731
             feature start_position end_position feature_strand insideFeature distancetoFeature shortestDistance fromOverlappingOrNearest
1 ENSMUSG00000086752      111796347    111800876              -      upstream            -54511            54511          NearestLocation
2 ENSMUSG00000038330       88627320     88634411              -        inside              3248             2599          NearestLocation
3 ENSMUSG00000095467      115411234    115411353              -    downstream             11629            10755          NearestLocation
4 ENSMUSG00000002489       89787111     89980080              -        inside             75422            74529          NearestLocation
5 ENSMUSG00000028214       11704457     11714752              +      upstream             -6376             4857          NearestLocation
  external_gene_name                                                                                   description Chr     Start       End
1            Gm11674                                      predicted gene 11674 [Source:MGI Symbol;Acc:MGI:3650971]  11 111855387 111856874
2             C87499                                 expressed sequence C87499 [Source:MGI Symbol;Acc:MGI:2140706]   4  88631163  88631812
3            Gm22243                                     predicted gene, 22243 [Source:MGI Symbol;Acc:MGI:5452020]   9 115399724 115400479
4              Tiam1                  T cell lymphoma invasion and metastasis 1 [Source:MGI Symbol;Acc:MGI:103306]  16  89904658  89905551
5                Gem GTP binding protein (gene overexpressed in skeletal muscle) [Source:MGI Symbol;Acc:MGI:99844]   4  11698081  11699600
  KCL_1 KCL_2 KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3
1    49   109    76           2           1           7         141           92         215          106         179          103
2     1     1     1          68          33          97          73           77          73           89          60           86
3     1    10     1          40          54          58          13           12          24           14          14           14
4     8     2    12          32          42          76          37           29          35           33          44           32
5     1     3     1          34          33          21           6           21          27           24          21           23
  Reads_Untreated_1 cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
1               101                 99                80                 98               140                133
2               151                 83               115                 82               209                112
3                53                 13                67                 13                76                 18
4                63                 31                73                 31               117                 41
5                56                 22                55                 22                51                 30

```

We try to use the narrow peak but this does NOT look any better

```R
(tb <- res$KCL_vs_CTR$result_deseq2 %>% as.data.frame %>% 
  tibble::rownames_to_column('id') %>% 
  tidyr::separate(col='id',into=c('id','tmp'),sep='\\.') %>% 
  mutate(id=sub(pattern='X',replacement = '',x = id)) %>% 
  left_join(.,count_matrix %>% tibble::rownames_to_column('id'),by=c('id'='id')) ) %>% head(5)

      id                tmp seqnames     start       end width strand Conc Conc_KLC Conc_Untreated  Fold  p.value      FDR   peak
1 106120 ENSMUSG00000085593     chr4 151531393 151532687  1295      * 4.72     1.37           5.65 -4.28 1.44e-12 2.28e-07 106120
2 100585 ENSMUSG00000038330     chr4  88631325  88631919   595      * 4.53    -0.12           5.50 -5.62 4.76e-10 3.76e-05 100585
3 151446 ENSMUSG00000095467     chr9 115399978 115400556   579      * 4.13    -0.12           5.09 -5.21 1.34e-08 7.06e-04 151446
4 114909 ENSMUSG00000045502     chr5 123855081 123855948   868      * 3.64    -0.12           4.59 -4.71 6.17e-07 2.44e-02 114909
5  67326 ENSMUSG00000095035    chr17  87208624  87209674  1051      * 5.57     4.61           6.14 -1.53 1.47e-06 4.35e-02  67326
             feature start_position end_position feature_strand insideFeature distancetoFeature shortestDistance fromOverlappingOrNearest
1 ENSMUSG00000085593      151376470    151379582              +    downstream            154923           151811          NearestLocation
2 ENSMUSG00000038330       88627320     88634411              -        inside              3086             2492          NearestLocation
3 ENSMUSG00000095467      115411234    115411353              -    downstream             11375            10678          NearestLocation
4 ENSMUSG00000045502      123863570    123865516              -    downstream             10435             7622          NearestLocation
5 ENSMUSG00000095035       87184105     87184225              -      upstream            -24399            24399          NearestLocation
  external_gene_name                                                           description Chr     Start       End KCL_1 KCL_2 KCL_3
1      4930589P08Rik        RIKEN cDNA 4930589P08 gene [Source:MGI Symbol;Acc:MGI:1914998]   4 151531393 151532687     6     1     1
2             C87499         expressed sequence C87499 [Source:MGI Symbol;Acc:MGI:2140706]   4  88631325  88631919     1     1     1
3            Gm22243             predicted gene, 22243 [Source:MGI Symbol;Acc:MGI:5452020]   9 115399978 115400556     1     1     1
4              Hcar2 hydroxycarboxylic acid receptor 2 [Source:MGI Symbol;Acc:MGI:1933383]   5 123855081 123855948     1     1     1
5            Gm22346             predicted gene, 22346 [Source:MGI Symbol;Acc:MGI:5452123]  17  87208624  87209674    32    31    16
  Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1
1          52          69          55          47           41          27           47          29           45                96
2          58          32          76          69           75          71           86          52           83               138
3          30          47          44           3           12          15           14           7           14                43
4          31          19          37           3            6           7            7           7            7                38
5          88          72          90          40            8          40            9          25            9                96
  cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
1                 44               112                 43               114                 59
2                 80               112                 80               184                108
3                 13                60                 13                62                 18
4                  7                26                  7                46                  9
5                  8                80                  8               101                 11

  
names(target) %>% lapply(function(x){
  tb %>% as.data.frame %>% 
    dplyr::filter(seqnames==str_c('chr',target[[x]][1])) %>%  
    dplyr::filter(start>target[[x]][2]-1000) %>% 
    dplyr::filter(end<target[[x]][3]+1000) %>% 
    mutate(GENE_FROM_PAPER=x) %>% dplyr::select(GENE_FROM_PAPER,everything())
}) %>% purrr::reduce(rbind)

  GENE_FROM_PAPER    id                tmp seqnames    start      end width strand Conc Conc_KLC Conc_Untreated  Fold p.value   FDR  peak
1          Map3k5 11443 ENSMUSG00000071369    chr10 20016182 20016676   495      * 4.80     4.23           5.20 -0.96  0.0188 0.991 11443
2             Arc 52140 ENSMUSG00000022602    chr15 74680363 74680780   418      * 3.88     3.80           3.95 -0.14  0.7760 0.996 52140
3            Per1 23128 ENSMUSG00000020893    chr11 69104639 69104979   341      * 4.50     4.35           4.64 -0.29  0.4410 0.991 23128
4          Jarid2 37016 ENSMUSG00000057531    chr13 44925676 44926018   343      * 5.57     5.22           5.86 -0.64  0.0279 0.991 37016
5           Fixb3 32852 ENSMUSG00000033731    chr12 99322540 99322865   326      * 3.94     3.40           4.33 -0.93  0.0516 0.991 32852
6           Fixb3 32851 ENSMUSG00000033731    chr12 99322070 99322339   270      * 4.24     4.24           4.25 -0.01  1.0000 1.000 32851
7           Tsgz1 72837 ENSMUSG00000046982    chr18 84028707 84029209   503      * 3.43     2.58           3.96 -1.38  0.0200 0.991 72837
             feature start_position end_position feature_strand insideFeature distancetoFeature shortestDistance fromOverlappingOrNearest
1 ENSMUSG00000071369       19934472     20142753              +        inside             81710            81710          NearestLocation
2 ENSMUSG00000022602       74669083     74672570              -      upstream             -7793             7793          NearestLocation
3 ENSMUSG00000020893       69095217     69109960              +        inside              9422             4981          NearestLocation
4 ENSMUSG00000057531       44922079     45002096              -        inside             76420             3597          NearestLocation
5 ENSMUSG00000033731       99341154     99361827              +      upstream            -18614            18289          NearestLocation
6 ENSMUSG00000033731       99341154     99361827              +      upstream            -19084            18815          NearestLocation
7 ENSMUSG00000046982       84011627     84086404              -        inside             57697            17080          NearestLocation
  external_gene_name                                                                          description Chr    Start      End KCL_1 KCL_2
1             Map3k5 mitogen-activated protein kinase kinase kinase 5 [Source:MGI Symbol;Acc:MGI:1346876]  10 20016182 20016676    21    10
2                Arc activity regulated cytoskeletal-associated protein [Source:MGI Symbol;Acc:MGI:88067]  15 74680363 74680780    14    25
3               Per1                         period circadian clock 1 [Source:MGI Symbol;Acc:MGI:1098283]  11 69104639 69104979    18    26
4             Dtnbp1                   dystrobrevin binding protein 1 [Source:MGI Symbol;Acc:MGI:2137586]  13 44925676 44926018    37    52
5      3300002A11Rik                       RIKEN cDNA 3300002A11 gene [Source:MGI Symbol;Acc:MGI:1919073]  12 99322540 99322865     8    15
6      3300002A11Rik                       RIKEN cDNA 3300002A11 gene [Source:MGI Symbol;Acc:MGI:1919073]  12 99322070 99322339    17    24
7              Tshz1             teashirt zinc finger family member 1 [Source:MGI Symbol;Acc:MGI:1346031]  18 84028707 84029209     3     9
  KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1
1    30          30          55          45          36           15          27           17          47           17                46
2     7          20          12          24          29           15          43           18          24           17                37
3    23          24          29          37          23            5          32            6          29            6                30
4    33          65          66          75          42            5          57            5          38            5                70
5    12          20          16          39          10            2          18            3          15            3                22
6    21          19          26          22          20            3          28            4          25            4                23
7     8          20          16          19           7            4          14            5          13            5                24
  cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
1                 16                71                 16                66                 21
2                 17                28                 16                46                 22
3                  6                35                  6                44                  7
4                  5                71                  5                82                  7
5                  2                18                  2                42                  3
6                  4                30                  4                27                  5
7                  4                20                  4                25                  6  GENE_FROM_PAPER    id                tmp seqnames    start      end width strand Conc Conc_KLC Conc_Untreated  Fold p.value   FDR  peak
1          Map3k5 11443 ENSMUSG00000071369    chr10 20016182 20016676   495      * 4.80     4.23           5.20 -0.96  0.0188 0.991 11443
2             Arc 52140 ENSMUSG00000022602    chr15 74680363 74680780   418      * 3.88     3.80           3.95 -0.14  0.7760 0.996 52140
3            Per1 23128 ENSMUSG00000020893    chr11 69104639 69104979   341      * 4.50     4.35           4.64 -0.29  0.4410 0.991 23128
4          Jarid2 37016 ENSMUSG00000057531    chr13 44925676 44926018   343      * 5.57     5.22           5.86 -0.64  0.0279 0.991 37016
5           Fixb3 32852 ENSMUSG00000033731    chr12 99322540 99322865   326      * 3.94     3.40           4.33 -0.93  0.0516 0.991 32852
6           Fixb3 32851 ENSMUSG00000033731    chr12 99322070 99322339   270      * 4.24     4.24           4.25 -0.01  1.0000 1.000 32851
7           Tsgz1 72837 ENSMUSG00000046982    chr18 84028707 84029209   503      * 3.43     2.58           3.96 -1.38  0.0200 0.991 72837
             feature start_position end_position feature_strand insideFeature distancetoFeature shortestDistance fromOverlappingOrNearest
1 ENSMUSG00000071369       19934472     20142753              +        inside             81710            81710          NearestLocation
2 ENSMUSG00000022602       74669083     74672570              -      upstream             -7793             7793          NearestLocation
3 ENSMUSG00000020893       69095217     69109960              +        inside              9422             4981          NearestLocation
4 ENSMUSG00000057531       44922079     45002096              -        inside             76420             3597          NearestLocation
5 ENSMUSG00000033731       99341154     99361827              +      upstream            -18614            18289          NearestLocation
6 ENSMUSG00000033731       99341154     99361827              +      upstream            -19084            18815          NearestLocation
7 ENSMUSG00000046982       84011627     84086404              -        inside             57697            17080          NearestLocation
  external_gene_name                                                                          description Chr    Start      End KCL_1 KCL_2
1             Map3k5 mitogen-activated protein kinase kinase kinase 5 [Source:MGI Symbol;Acc:MGI:1346876]  10 20016182 20016676    21    10
2                Arc activity regulated cytoskeletal-associated protein [Source:MGI Symbol;Acc:MGI:88067]  15 74680363 74680780    14    25
3               Per1                         period circadian clock 1 [Source:MGI Symbol;Acc:MGI:1098283]  11 69104639 69104979    18    26
4             Dtnbp1                   dystrobrevin binding protein 1 [Source:MGI Symbol;Acc:MGI:2137586]  13 44925676 44926018    37    52
5      3300002A11Rik                       RIKEN cDNA 3300002A11 gene [Source:MGI Symbol;Acc:MGI:1919073]  12 99322540 99322865     8    15
6      3300002A11Rik                       RIKEN cDNA 3300002A11 gene [Source:MGI Symbol;Acc:MGI:1919073]  12 99322070 99322339    17    24
7              Tshz1             teashirt zinc finger family member 1 [Source:MGI Symbol;Acc:MGI:1346031]  18 84028707 84029209     3     9
  KCL_3 Untreated_1 Untreated_2 Untreated_3 Reads_KCL_1 cReads_KCL_1 Reads_KCL_2 cReads_KCL_2 Reads_KCL_3 cReads_KCL_3 Reads_Untreated_1
1    30          30          55          45          36           15          27           17          47           17                46
2     7          20          12          24          29           15          43           18          24           17                37
3    23          24          29          37          23            5          32            6          29            6                30
4    33          65          66          75          42            5          57            5          38            5                70
5    12          20          16          39          10            2          18            3          15            3                22
6    21          19          26          22          20            3          28            4          25            4                23
7     8          20          16          19           7            4          14            5          13            5                24
  cReads_Untreated_1 Reads_Untreated_2 cReads_Untreated_2 Reads_Untreated_3 cReads_Untreated_3
1                 16                71                 16                66                 21
2                 17                28                 16                46                 22
3                  6                35                  6                44                  7
4                  5                71                  5                82                  7
5                  2                18                  2                42                  3
6                  4                30                  4                27                  5
7                  4                20                  4                25                  6
```
</details>

- Jarid2

The location of this gene shown in the graph is in another gene __Dtnbp1__. 

![image](https://user-images.githubusercontent.com/3407502/67960347-01a8ae00-fbf2-11e9-835f-fed81ef96b91.png)
