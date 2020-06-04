This is a not for the new implementation of misassignment % code.

The fumular from paper:
![image](https://user-images.githubusercontent.com/3407502/83750067-a4c81700-a65c-11ea-8434-6b04e438228f.png)

I am going to us _f1_ for the top fpkm, and _f2_ for the bottom one.


sometimes we will have paired co-culture samples as a reference to calculate the %. 
In this case, _f1_ can either be 
- if treated as paired, n by m matrix with n genes/m samples (1 fpkm per sample)
- if treated as unpaired, n by 1 matrix with n genes (1 fpkm for all samples)

I tested the effect of these two approaches and plotted the resulting %
![image](https://user-images.githubusercontent.com/3407502/83750551-5e26ec80-a65d-11ea-86c4-ed9aa15a8618.png)

Notice that there are a few genes have high % in the paired approach but are 0 in the unpaired approach.

Here is the debug table:
![image](https://user-images.githubusercontent.com/3407502/83750035-92e67400-a65c-11ea-8c38-bcd922621a8b.png)


