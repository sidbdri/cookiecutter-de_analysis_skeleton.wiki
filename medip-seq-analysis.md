This is a wiki to keep track of what I did to develop the medip-seq analysis scripts.

The scripts are based on the [glucose project](https://github.com/sidbdri/glucose_epigenetics). 



## 1. Sargasso 
Sargasso parameter test results can be found [here](https://github.com/sidbdri/glucose_epigenetics/wiki/medip-seq)
It seems that the 4 mismatches/10 mismatches gave the best results, thus we choose to use this for now.


## 2. Peak calling
- [MACS](https://github.com/taoliu/MACS)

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

Question: do we really want to use 20CC as a base condition?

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

</details>

<details><summary> MEDIPS </summary>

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

</details>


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