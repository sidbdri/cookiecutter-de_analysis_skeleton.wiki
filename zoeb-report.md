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
![image](https://user-images.githubusercontent.com/3407502/66862766-7ee4e980-ef89-11e9-8565-fb0c27dc7ca4.png)

- The second comparison above requires all samples from batch 1 comparing to all samples from batch 2. It is probably difficult to distinguish the real difference from potential batch effects in this case. 

- This further shows the largest differences are the two batches(could be the real effect we don't know.)
![image](https://user-images.githubusercontent.com/3407502/66862863-b18ee200-ef89-11e9-8c8f-a9ab066f94b2.png)

---
- Not very clean PCA when removing the batch 2. Replicate 2 seems a bit wired.
![image](https://user-images.githubusercontent.com/3407502/66862869-b6ec2c80-ef89-11e9-908f-048cb6d2df82.png)

- This is also reflected in the check_cell type output:
![image](https://user-images.githubusercontent.com/3407502/66865813-f289f500-ef8f-11e9-8f67-11545c809311.png)


- Where replicate 1 has very low gene expression of MICROGLIA marker gene, compared to other replicates.
![image](https://user-images.githubusercontent.com/3407502/66865940-3b41ae00-ef90-11e9-9c40-8cca222691fd.png)


</details>

<details><summary> DE </summary>
Not much difference from the first three comparisons within the same batch, as expected from the PCA. Should we try to exclude replicate 1?

![image](https://user-images.githubusercontent.com/3407502/66867362-04b96280-ef93-11e9-9d2b-9cdc4e26b189.png)


Huge difference between batch, again this may be batch or real effect, or both. We cannot really make a conclusion.

Comparison | DESeq_model_formula | Condition_tested | Total_number_of_samples_data | Base_level_condition | Number_of_samples_in_base_level_condition | Sample_names_in_base_level_condition | Comparison_level_condition | Number_of_samples_in_comparison_level_condition | Sample_names_in_comparison_level_condition | p.adj.cutoff | Up_regulated | Down_regulated | D.E.total
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
stim_vs_contra | ~rep + tissue | tissue | 10 | contra | 5 | TBS_contra-1,TBS_contra-2,10Hz_contra-1,10Hz_contra-2,10Hz_contra-3 | stim | 5 | TBS_stim-1,TBS_stim-2,10Hz_stim-1,10Hz_stim-2,10Hz_stim-3 | 0.05 | 0 | 1 | 1
TenHz_stim_vs_contra | ~rep + tissue | tissue | 6 | contra | 3 | 10Hz_contra-1,10Hz_contra-2,10Hz_contra-3 | stim | 3 | 10Hz_stim-1,10Hz_stim-2,10Hz_stim-3 | 0.05 | 5 | 1 | 6
TBS_stim_vs_contra | ~rep + tissue | tissue | 4 | contra | 2 | TBS_contra-1,TBS_contra-2 | stim | 2 | TBS_stim-1,TBS_stim-2 | 0.05 | 5 | 1 | 6
stim_10Hz_vs_TBS | ~frequencies | frequencies | 5 | TBS | 2 | TBS_stim-1,TBS_stim-2 | 10Hz | 3 | 10Hz_stim-1,10Hz_stim-2,10Hz_stim-3 | 0.05 | 52 | 20 | 72
contra_vs_awake | ~batch | batch | 15 | 1 | 10 | TBS_stim-1,TBS_stim-2,TBS_contra-1,TBS_contra-2,10Hz_stim-1,10Hz_stim-2,10Hz_stim-3,10Hz_contra-1,10Hz_contra-2,10Hz_contra-3 | 2 | 5 | Awake-1,Awake-2,Awake-3,Awake-4,Awake-5 | 0.05 | 8076 | 6587 | 14663

</details>
