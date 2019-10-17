<details><summary> note from zoeb </summary>

- The experiment consists of stimulated brain tissue, along with paired non-stimulated tissue from the contralateral cortex. 
- There are 5 x stimulated tissue (with "stim" in the sample name), with 5 x contralateral controls (with "contra" in the sample name). 
- I was hoping for 3 different types of comparisons:

1. Stim vs Contra: 
- Could the first differential gene-expression analysis compare all stim samples vs contra samples?
- The samples are paired (i.e. stim-1 is from same mouse as contra-1). 
- If time is limited, this analysis should be the priority.

2. Contra vs Awake
- Could the contra samples, and stim samples be compared to the 5 x awake samples from the RNA-seq project: 180213 - Zoeb anesthesia-20180218T194127? These samples will not paired.

3. 10Hz vs TBS
- Due to time-limitations, we have mixed the stim samples and they consist of mice stimulated with two different frequencies.  3 x samples use 10Hz stimulation, whilst 2 x samples use TBS stimulation. I appreciate that the low sample numbers in each group might make meaningful analysis tricky, but if possible, would you be able to see whether there is a difference between 10hz stim vs paired contra, TBS stim vs paired contra and 10hz stim vs TBS stim samples? 

</details>

<details><summary>QC</summary>

Sample setup:

I realized that the pairing is probably wrong when doing the stim_vs_contra comparison. There are 4 samples marked as replicate 1 when they are actually only 2 biology replicate. Instead of using the replicate number, I create another column indicating the same mouse across samples.

![image](https://user-images.githubusercontent.com/3407502/66998871-e9eb0900-f0cc-11e9-8910-ff7c62ef096a.png)

- The second comparison above requires samples from batch edinburgh comparing to samples from batch cambridge. It is probably difficult to distinguish the real difference from potential batch effects in this case. 

- This further shows the largest differences are the two batches(could be the real effect we don't know.)

![image](https://user-images.githubusercontent.com/3407502/67002409-beb7e800-f0d3-11e9-8832-9fd6f34878ef.png)

---
- Not very clean PCA when removing the awake samples. 
![image](https://user-images.githubusercontent.com/3407502/67002458-dc854d00-f0d3-11e9-8fb3-4107022b908f.png)

![image](https://user-images.githubusercontent.com/3407502/67002565-19e9da80-f0d4-11e9-9c9d-c31e0fed88b3.png)

- 10Hz_stim-1 and 10Hz_contra-1 are from the same mouse which behave differently from others. Maybe something wrong with this mouse?

</details>

<details><summary> DE </summary>
- Not much difference from the comparisons within the edinburgh batch, as expected from the PCA. A huge difference between batch, again this may be batch or real effect, or both. We cannot really make a conclusion.

![image](https://user-images.githubusercontent.com/3407502/67003020-025f2180-f0d5-11e9-928d-c7679f1649e4.png)


|Comparison           |DESeq_model_formula |Condition_tested | Total_number_of_samples_data|Base_level_condition | Number_of_samples_in_base_level_condition|Sample_names_in_base_level_condition                                                                                          |Comparison_level_condition | Number_of_samples_in_comparison_level_condition|Sample_names_in_comparison_level_condition                | p.adj.cutoff| Up_regulated| Down_regulated| D.E.total|
|:--------------------|:-------------------|:----------------|----------------------------:|:--------------------|-----------------------------------------:|:-----------------------------------------------------------------------------------------------------------------------------|:--------------------------|-----------------------------------------------:|:---------------------------------------------------------|------------:|------------:|--------------:|---------:|
|all_stim_vs_contra   |~mouse_id + tissue  |tissue           |                           10|contra               |                                         5|TBS_contra-1,TBS_contra-2,10Hz_contra-1,10Hz_contra-2,10Hz_contra-3                                                           |stim                       |                                               5|TBS_stim-1,TBS_stim-2,10Hz_stim-1,10Hz_stim-2,10Hz_stim-3 |         0.05|           43|             27|        70|
|TenHz_stim_vs_contra |~mouse_id + tissue  |tissue           |                            6|contra               |                                         3|10Hz_contra-1,10Hz_contra-2,10Hz_contra-3                                                                                     |stim                       |                                               3|10Hz_stim-1,10Hz_stim-2,10Hz_stim-3                       |         0.05|            5|              1|         6|
|TBS_stim_vs_contra   |~mouse_id + tissue  |tissue           |                            4|contra               |                                         2|TBS_contra-1,TBS_contra-2                                                                                                     |stim                       |                                               2|TBS_stim-1,TBS_stim-2                                     |         0.05|            5|              1|         6|
|stim_10Hz_vs_TBS     |~frequencies        |frequencies      |                            5|TBS                  |                                         2|TBS_stim-1,TBS_stim-2                                                                                                         |10Hz                       |                                               3|10Hz_stim-1,10Hz_stim-2,10Hz_stim-3                       |         0.05|           52|             20|        72|
|contra_10Hz_vs_TBS   |~frequencies        |frequencies      |                            5|TBS                  |                                         2|TBS_contra-1,TBS_contra-2                                                                                                     |10Hz                       |                                               3|10Hz_contra-1,10Hz_contra-2,10Hz_contra-3                 |         0.05|            0|              0|         0|
|contrastim_vs_awake  |~batch              |batch            |                           15|edinburgh            |                                        10|TBS_stim-1,TBS_stim-2,TBS_contra-1,TBS_contra-2,10Hz_stim-1,10Hz_stim-2,10Hz_stim-3,10Hz_contra-1,10Hz_contra-2,10Hz_contra-3 |cambridge                  |                                               5|Awake-1,Awake-2,Awake-3,Awake-4,Awake-5                   |         0.05|         5759|           6029|     11788|
|contra_vs_awake      |~tissue             |tissue           |                           10|contra               |                                         5|TBS_contra-1,TBS_contra-2,10Hz_contra-1,10Hz_contra-2,10Hz_contra-3                                                           |Awake                      |                                               5|Awake-1,Awake-2,Awake-3,Awake-4,Awake-5                   |         0.05|         5463|           5424|     10887|


</details>


<details><summary>removing '10Hz_stim-1' and '10Hz_contra-1' </summary>
I tried removing the wired samples from the test ('10Hz_stim-1' and '10Hz_contra-1', see above QC section) and I re-ran the comparison. I got **less** DE genes this way.

![image](https://user-images.githubusercontent.com/3407502/66999081-451cfb80-f0cd-11e9-8765-ea4ff32e7945.png)

![image](https://user-images.githubusercontent.com/3407502/66999620-43a00300-f0ce-11e9-9b94-8a7423cd0363.png)

![image](https://user-images.githubusercontent.com/3407502/67000873-7fd46300-f0d0-11e9-84eb-7ef2d620cf8b.png)

|Comparison           |DESeq_model_formula |Condition_tested | Total_number_of_samples_data|Base_level_condition | Number_of_samples_in_base_level_condition|Sample_names_in_base_level_condition                                                                |Comparison_level_condition | Number_of_samples_in_comparison_level_condition|Sample_names_in_comparison_level_condition    | p.adj.cutoff| Up_regulated| Down_regulated| D.E.total|
|:--------------------|:-------------------|:----------------|----------------------------:|:--------------------|-----------------------------------------:|:---------------------------------------------------------------------------------------------------|:--------------------------|-----------------------------------------------:|:---------------------------------------------|------------:|------------:|--------------:|---------:|
|all_stim_vs_contra   |~mouse_id + tissue  |tissue           |                            8|contra               |                                         4|TBS_contra-1,TBS_contra-2,10Hz_contra-2,10Hz_contra-3                                               |stim                       |                                               4|TBS_stim-1,TBS_stim-2,10Hz_stim-2,10Hz_stim-3 |         0.05|           24|              2|        26|
|TenHz_stim_vs_contra |~mouse_id + tissue  |tissue           |                            4|contra               |                                         2|10Hz_contra-2,10Hz_contra-3                                                                         |stim                       |                                               2|10Hz_stim-2,10Hz_stim-3                       |         0.05|            2|              1|         3|
|TBS_stim_vs_contra   |~mouse_id + tissue  |tissue           |                            4|contra               |                                         2|TBS_contra-1,TBS_contra-2                                                                           |stim                       |                                               2|TBS_stim-1,TBS_stim-2                         |         0.05|            5|              1|         6|
|stim_10Hz_vs_TBS     |~frequencies        |frequencies      |                            4|TBS                  |                                         2|TBS_stim-1,TBS_stim-2                                                                               |10Hz                       |                                               2|10Hz_stim-2,10Hz_stim-3                       |         0.05|           14|             10|        24|
|contra_10Hz_vs_TBS   |~frequencies        |frequencies      |                            4|TBS                  |                                         2|TBS_contra-1,TBS_contra-2                                                                           |10Hz                       |                                               2|10Hz_contra-2,10Hz_contra-3                   |         0.05|            0|              1|         1|
|contrastim_vs_awake  |~batch              |batch            |                           13|edinburgh            |                                         8|TBS_stim-1,TBS_stim-2,TBS_contra-1,TBS_contra-2,10Hz_stim-2,10Hz_stim-3,10Hz_contra-2,10Hz_contra-3 |cambridge                  |                                               5|Awake-1,Awake-2,Awake-3,Awake-4,Awake-5       |         0.05|         6187|           6313|     12500|
|contra_vs_awake      |~tissue             |tissue           |                            9|contra               |                                         4|TBS_contra-1,TBS_contra-2,10Hz_contra-2,10Hz_contra-3                                               |Awake                      |                                               5|Awake-1,Awake-2,Awake-3,Awake-4,Awake-5       |         0.05|         5424|           5339|     10763|

</details>

# follow_Arc_Fos 
<details><summary>following Arc and Fos </summary>
Zoeb gave me two genes(Arc and Fos) to follow which are expected to have higher expression in the stim samples
- 10Hz_contra-3 sample seems to have a higher expression of the two genes which is not what we are expected?
- I **DIDN'T** observe a consistent higher express in the simulated samples.

![image](https://user-images.githubusercontent.com/3407502/67003540-13f4f900-f0d6-11e9-9025-06aa5f23baaa.png)

|gene               |gene_name |chromosome | entrez_id| TBS_stim-1_fpkm| TBS_stim-2_fpkm| TBS_contra-1_fpkm| TBS_contra-2_fpkm| 10Hz_stim-2_fpkm| 10Hz_stim-3_fpkm| 10Hz_contra-2_fpkm| 10Hz_contra-3_fpkm| Awake-1_fpkm| Awake-2_fpkm| Awake-3_fpkm| Awake-4_fpkm| Awake-5_fpkm|
|:------------------|:---------|:----------|---------:|---------------:|---------------:|-----------------:|-----------------:|----------------:|----------------:|------------------:|------------------:|------------:|------------:|------------:|------------:|------------:|
|ENSMUSG00000022602 |Arc       |15         |     11838|        14.99772|        19.98471|          15.18807|          22.07339|          38.1892|          22.6129|         32.35009|           35.79593|           19.03409|           47.81567|     91.02272|     9.877998|     69.20638|     87.39959|     107.2491|
|ENSMUSG00000021250 |Fos       |12         |     14281|        16.88681|        30.22997|          6.867761|          4.128575|         7.007772|         36.83617|          25.5888|           1.469794|           5.970388|           35.56677|     14.10657|     1.575179|     10.85794|     15.67183|     15.11899|
</details>
