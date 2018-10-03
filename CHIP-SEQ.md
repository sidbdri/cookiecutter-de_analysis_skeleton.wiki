# Chip-Seq

> ChIP-Seq enables a thorough examination of the interactions between proteins and nucleic acids on a genome-wide scale. *[illumina ChIP-seq website](https://www.illumina.com/techniques/sequencing/dna-sequencing/chip-seq.html)

> ChIP-Seq identifies the binding sites of DNA-associated proteins and can be used to map global binding sites for a given protein. Unlike arrays and other approaches used to investigate the epigenome, which are inherently biased because they require probes derived from known sequences, ChIP-Seq does not require prior knowledge. ChIP-Seq delivers genome-wide profiling with massively parallel sequencing, generating millions of counts across multiple samples for cost-effective, precise analysis. *[illumina ChIP-seq website](https://www.illumina.com/techniques/sequencing/dna-sequencing/chip-seq.html)

---

# Note from reading : [Practical Guidelines for the Comprehensive Analysis of ChIP-seq Data](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1003326)


<details><summary>Note</summary>

## Steps: 
* Experimental
1. cross-links bound proteins to chromatin
2. fragments the chromatin 
3. captures the DNA fragments bound to one protein using an antibody specific to it
4. sequences the ends of the captured fragments using next-generation sequencing (NGS)
5. Computational mapping of the sequenced DNA identifies the genomic locations
* Computational
6. QC
7. Peak calling
8. Differential Binding Analysis

### Sequencing Depth
> For mammalian transcription factors (TFs) and chromatin modifications such as enhancer-associated histone marks, which are typically localized at specific, narrow sites and have on the order of thousands of binding sites, 20 million reads may be adequate (4 million reads for worm and fly TFs).

> Proteins with more binding sites (e.g., RNA Pol II) or broader factors, including most histone marks, will require more reads, up to 60 million for mammalian ChIP-seq.

> Importantly, control samples should be sequenced significantly deeper than the ChIP ones in a TF experiment and in experiments involving diffused broad-domain chromatin data. 

> To ensure that the chosen sequencing depth was adequate, a **saturation analysis** is recommended—the peaks called should be consistent when the next two steps (read mapping and peak calling) are performed on increasing numbers of reads chosen at random from the actual reads.

### Read Mapping and Quality Metrics

* Bowtie(2) 
* BWA
* SOAP
* MAQ


* FastQC
* Phred quality scores
* sickle
* preseq 
* ENCODE

> It is important to consider the percentage ofuniquely mapped reads reported by the mapper. The percentage varies between organisms, and for human, mouse, or Arabidopsis ChIP-seq data, above 70% uniquely mapped reads is normal, whereas less than 50% may be cause for concern.

> A low percentage of uniquely mapped reads often is due either
> * excessive amplification in the PCR step, 
> * inadequate read length, 
> * problems with the sequencing platform,
> * or ChIPed proteins it may be unavoidable (e.g., if the protein binds frequently in repetitive DNA)

> The read mappers are designed to allow a (user-settable) number of mismatches in the reads, and it is important to choose this parameter to be appropriate with the NGS platform being used (consult the manufacturer).

> A final potential cause of high numbers of ‘‘multi- mapping’’ reads is that the protein binds frequently in regions of repeated DNA. Using paired-end sequencing to reduce the mapping ambiguity may help.

> Note that multi-mapping will be ignored (filtered out) by most peak-calling algorithms

> After mapping, the signal-to-noise ratio(SNR) of the ChIP-seq experiment should be assessed to detect several possible failure modes including insufficient enrichment by immunoprecipitation step, poor fragment-size selection, or insufficient sequencing depth. for example via quality metrics such as strand cross-correlation (build in MACS) or IP enrichment estimation using the software package CHANCE.

### Peak calling

* [BayesPeak](http://bioconductor.org/packages/release/bioc/html/BayesPeak.html)
* [BEADS§](http://beads.sourceforge.net/)
* [CCAT](http://cmb.gis.a-star.edu.sg/ChIPSeq/paperCCAT.htm)
* [CisGenome](http://www.biostat.jhsph.edu/~hji/cisgenome/)
* [CSAR](http://bioconductor.org/packages/release/bioc/html/CSAR.html)
* [dPeak](http://www.stat.wisc.edu/~chungdon/dpeak/)
* [GPS/GEM](http://cgs.csail.mit.edu/gps/)
* [HPeak](http://www.sph.umich.edu/csg/qin/HPeak/)
* [MACS](https://github.com/taoliu/MACS/)
* [NarrowPeaks](http://bioconductor.org/packages/release/bioc/html/NarrowPeaks.html)
* [PeakAnalyzer/ PeakSplitter](http://www.bioinformatics.org/peakanalyzer)
* [PeakRanger](http://ranger.sourceforge.net/)
* [PeakSeq](http://info.gersteinlab.org/PeakSeq)
* [polyaPeak](http://web1.sph.emory.edu/users/hwu30/polyaPeak.html)
* [RSEG](http://smithlab.usc.edu/histone/rseg/)
* [SICER](http://home.gwu.edu/~wpeng/Software.htm)
* [SIPeS](http://gmdd.shgmo.org/Computational-Biology/ChIP-Seq/download/SIPeS)
* [SISSRs](http://sissrs.rajajothi.com/)
* [SPP](http://compbio.med.harvard.edu/Supplements/ChIP-seq/)
* [USeq](http://sourceforge.net/projects/useq/)
* [ZINBA](http://code.google.com/p/zinba/)

> predict the regions of the genome where the ChIPed protein is bound by finding regions with significant numbers of mapped reads (peaks)

> A fine balance between sensitivity and specificity depends on choosing an appropriate peak-calling algorithm and normalization method based on the type of protein ChIPed

> It is strongly recommended that mapped reads from a control sample be used (e.g., from input DNA), although some peak callers can use GC content or mappability as information necessary to assess the level of non-specific or back- ground binding.

> Duplicate reads (same 59 end) can be removed before peak calling to improve specificity 

> Existing peak callers have many user-settable parameters that can greatly affect the number and quality of the peaks called. For instance, the enrichment metric for most peak callers, such as p-value or FDR, could be hugely affected by the statistical model used, the sequencing depth, or the actual number of binding sites in the genome. Thus, using the same p-value or FDR threshold does not ensure that the numbers ofpeaks called are comparable across libraries and diffe- rent peak callers. A better approach is to threshold the irreproducible discovery rate (IDR), which, along with motif analysis, can also aid in choosing the best peak-calling algorithm and parameter settings.

### Assessment of Reproducibility

> To ensure that experimental results are reproducible, it is recommended to perform at least two biological replicates of each ChIP-seq experiment and examine the reproducibility of both the reads and identified peaks.

> reproducibility of the reads can be measured by Pearson correlation coefficient (PCC) of the (mapped) read counts at each genomic position. (The range of PCC is typically from 0.3–0.4 (for unrelated samples) to .0.9 (for replicate samples in high-quality experiments)

> Low values typically suggest one or both replicates may be oflow quality.

> However, this quantity can be dominated by a small number of very highly enriched regions, so it may not reflect the reproducibility for regions that are less enriched. Thus it is important to remove the artefact regions with high ChIP signals, such as regions near centromeres, telomeres, satellite repeats, and ENCODE and 1000 Genomes blacklisted regions, before computing the PCC. 

> To measure the reproducibility at the level of peak calling, IDR analysis can be applied to the two sets of peaks identified from a pair of replicates. 

> This analysis assesses the rank consistency of identified peaks between replicates, and outputs the number of peaks that pass a user-specified reproducibility threshold (e.g., IDR= 0.05).

> It has been reported that using a reproducibility- based metric (e.g., IDR) rather than an enrichment-based metric (e.g., FDR or p- value) makes the numbers of peaks declared more comparable across experi- ments. In addition, IDR analysis can also be used for comparing and selecting peak callers and identifying experiments with low quality.


### Differential Binding Analysis

* BEDTools
* DIME
* MAnorma

[ChIPDiff](http://cmb.gis.a-star.edu.sg/ChIPSeq/paperChIPDiff.htm)  Differential histone modification sites using a hidden Markov model
[Comparative ChIP-seq](http://www.starklab.org/data/bardet_natprotoc_2011/)  Fold change ratio between normalized peak heights
[DBChIP](http://pages.cs.wisc.edu/~kliang/DBChIP/)  Assigns uncertainty measures in a test of non-differential binding (uses edgeR)
[DESeq§](http://www.bioconductor.org/packages/release/bioc/html/DESeq.html)  Test based on a model using the negative binomial distribution
[DiffBind](http://www.bioconductor.org/packages/release/bioc/html/DiffBind.html)  Differential binding affinity analysis (uses edgeR and DESeq)
[DIME](http://cran.r-project.org/web/packages/DIME/)  Differential identiﬁcation using mixtures ensemble
[edgeR§](http://www.bioconductor.org/packages/release/bioc/html/edgeR.html)  Empirical Bayes estimation and exact tests based on the negative binomial distribution
[MACS (version 2)](https://github.com/taoliu/MACS/)  Differential peak detection based on paired four bedGraph files
[MAnorm](http://bcb.dfci.harvard.edu/~gcyuan/MAnorm/MAnorm.htm)  Robust regression to derive a linear model
[MMDiff](http://bioconductor.org/packages/release/bioc/html/MMDiff.html)  Differences in shape using Kernel methods
[NarrowPeaks](http://bioconductor.org/packages/release/bioc/html/NarrowPeaks.html)  Shape-based analysis of variation using functional PCA
[POLYPHEMUS](http://cran.r-project.org/web/packages/polyphemus/)  Non-linear normalization on RNA Pol II profiling


> In order to increase sensitivity for detecting differentially bound regions (at the expense of increasing the number of false positives), more relaxed thresholds can be used to find peaks at each condition. Then, depending on the biological question, the sets of peaks called in any of the conditions can be considered separately or collapsed into one or more meaningful lists of consensus peak regions.

### Peak Annotation

* BEDTools
* Bioconductor package ChIPpeakAnno
* CEAS

> The aim ofthe annotation is to associate the ChIP-seq peaks with functionally relevant genomic regions, such as gene promoters, transcription start sites, inter-genic regions, etc.

> In the first step, one uploads the peaks and reads (in an appropriate format, e.g., BED or GFF for peaks, WIG or bedGraph for normalized read coverage; for example in a genome browser, where regions can be manually examined in search for associations with annotated genomic features.

> A systematic analysis can also be performed using tools in packages such as BEDTools to compute the distance from each peak to the nearest landmark (e.g., TSS), or to identify the genes within a given distance of a peak. 

> The output of such ‘‘location analyses,’’ obtained can be further cor- related with expression data (e.g., to determine if proximity of a gene to a peak is correlated with its expression) or subjected to a gene ontology analysis (e.g., to determine if the ChIPed protein is involved in particular biological processes).

> Sometimes, the reads densities rela- tive to a specific annotated feature are plotted and compared across different samples, thus revealing protein-binding pattern differences between them


### Motif Analysis

> When the motif of the ChIPed protein is already known, motif analysis provides validation of the success of the experiment. **QC**

> Even when the motif is not known before hand, identifying a centrally located motif in a large fraction of the peaks by motif analysis is indicative of a successful experiment.

> Motif analysis is applied to the genomic regions identified by peak-calling algorithms. Hence, the first step in motif analysis is to assemble a set of genomic sequences in FASTA format corresponding to all the significant ChIP-seq peaks.


### outlook

> The number of false positive peaks can be reduced both experimentally and computationally
> * Improving antibody specificity
> * Another way to eliminate massive amounts of false positive peaks is to limit the regulatory binding sites to nucleosome-depleted regions, which are accessible for regulator binding. （94% of the human transcription factor binding sites fell into DNase hypersensitivity regions）

> therefore we recommend using several methods for peak calling.

> distal regulatory region (3D structure)
> * chromatin interaction analysis by paired-end tags (CHIA-PET)
> * chromosome conformation capture assays

## alignment tool

bowtie2


## peak calling 

### [MACS](http://liulab.dfci.harvard.edu/MACS/index.html) 

[Nature Protocols Paper](https://www.nature.com/articles/nprot.2012.101)

[Github](https://github.com/taoliu/MACS)

### [DFilter](https://www.nature.com/articles/nbt.2596)

## Differential peak calling 

see [wiki](https://en.wikipedia.org/wiki/Peak_calling)

</details>


--- 
<details><summary>img</summary>

![image](https://user-images.githubusercontent.com/3407502/45561521-dc1ae280-b83f-11e8-91f4-103d78f596d2.png)

![some video intro](https://www.ebi.ac.uk/training/online/course/ebi-next-generation-sequencing-practical-course/chip-seq-analysis/chip-seq-practical)

![CHIP-SEQ](http://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#getting-started-with-bowtie-2-lambda-phage-example)

![image](https://user-images.githubusercontent.com/3407502/45498022-19646f00-b771-11e8-93ce-60b498668908.png)


![image](https://user-images.githubusercontent.com/3407502/45498315-ac9da480-b771-11e8-98f0-6836414ef84a.png)


![image](https://user-images.githubusercontent.com/3407502/45498918-1ff3e600-b773-11e8-8831-24118fd606db.png)

</details>







QC:
fastqc
alignment result %









---
---
---
<details><summary>Bowtie2</summary>

# [Bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#getting-started-with-bowtie-2-lambda-phage-example):
## build index

$BT2_HOME/bowtie2-build $BT2_HOME/example/reference/lambda_virus.fa lambda_virus

## align
### unpaired
```bash
$BT2_HOME/bowtie2 -x lambda_virus -U $BT2_HOME/example/reads/reads_1.fq -S eg1.sam

10000 reads; of these:
  10000 (100.00%) were unpaired; of these:
    596 (5.96%) aligned 0 times
    9404 (94.04%) aligned exactly 1 time
    0 (0.00%) aligned >1 times
94.04% overall alignment rate
```

### paired
```bash
$BT2_HOME/bowtie2 -x lambda_virus -1 $BT2_HOME/example/reads/reads_1.fq -2 $BT2_HOME/example/reads/reads_2.fq -S eg2.sam

10000 reads; of these:
  10000 (100.00%) were paired; of these:
    834 (8.34%) aligned concordantly 0 times
    9166 (91.66%) aligned concordantly exactly 1 time
    0 (0.00%) aligned concordantly >1 times
    ----
    834 pairs aligned concordantly 0 times; of these:
      42 (5.04%) aligned discordantly 1 time
    ----
    792 pairs aligned 0 times concordantly or discordantly; of these:
      1584 mates make up the pairs; of these:
        1005 (63.45%) aligned 0 times
        579 (36.55%) aligned exactly 1 time
        0 (0.00%) aligned >1 times
94.97% overall alignment rate
```
### local align
```bash
$BT2_HOME/bowtie2 --local -x lambda_virus -U $BT2_HOME/example/reads/longreads.fq -S eg3.sam

6000 reads; of these:
  6000 (100.00%) were unpaired; of these:
    158 (2.63%) aligned 0 times
    5636 (93.93%) aligned exactly 1 time
    206 (3.43%) aligned >1 times
97.37% overall alignment rate
```

### turn into bam
```
sambamba view -S -f bam eg2.sam > eg2.bam
sambamba sort eg2.bam


bowtie2 sam output tag: https://www.biostars.org/p/144687/
```

NH:i:1   multimaps
HI:i:1  
AS:i:90 alignment_scores
nM:i:4 mismatches


---
AS:i: alignment score generated by aligner
CC:Z: reference name of the next hit; "=" for the same chromosome
CP:i: leftmost coordinate of the next hit
HI:i: query hit index, indicating the alignment record is the i-th one stored in SAM
MD:Z: string for mismatching positions.
NH:i: number of reported alignments that contains the query in the current record.
NM:i: edit distance to the reference, including ambiguous bases but excluding clipping
XG:i: the number of gap extensions, for both read and reference gaps, in the alignment.
XM:i: the number of mismatches in the alignment
XN:i: the number of ambiguous bases in the reference covering this alignment
XO:i: the number of gap opens, for both read and reference gaps, in the alignment.
XS:Z: if either fr-firststrand or fr-secondstrand is specified, every read alignment will have an XS attribute tag as explained below. 
YT:Z: value of UU indicates the read was not part of a pair. Value of CP indicates the read was part of a pair and the pair aligned concordantly. Value of DP indicates the read was part of a pair and the pair aligned discordantly. Value of UP indicates the read was part of a pair but the pair failed to aligned either concordantly or discordantly. Filtering: #filtering

</details>





<details><summary>todos </summary>

* [sam tags](http://samtools.github.io/hts-specs/SAMv1.pdf)
* [bowtie2 tags](http://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#bowtie2-build-opt-fields-as)
* [star manual](http://labshare.cshl.edu/shares/gingeraslab/www-data/dobin/STAR/STAR.posix/doc/STARmanual.pdf)
* [bowtie2 MAPQ](http://biofinysics.blogspot.com/2014/05/how-does-bowtie2-assign-mapq-scores.html)


### Mismatches
* use 'XM' instead of 'nM', but have to sum up the 'XM' from the two reads of a pair.

star: nM is the number of mismatches per (paired) alignment, not to be confused with NM, which is
the number of mismatches in each mate

bowtie: XN:i:<N> The number of ambiguous bases in the reference covering this alignment, this is PER reads, thus need to be sum up. Double check this.

* 'NM' was defined as the edit distance in the sam doc. double check the STAR 'nM' is number of mismatches, not edit distance, and find out 'NM' in STAR means.

### MultiMap
* remove unmapped reads from bowtie output. (--no-unal)
* include multimappings
* count multimapping from filters in python code, as the 'NH' is not available in bowtie output

### Primary alignment
* check AS/XS tags see if we can work out this, by default, bowtie only output best aslignment, which might be good enough. check doc:
```bash
 Reporting:
  (default)          look for multiple alignments, report best, with MAPQ
   OR
  -k <int>           report up to <int> alns per read; MAPQ not meaningful
   OR
  -a/--all           report all alignments; very slow, MAPQ not meaningful 
```

</details>










