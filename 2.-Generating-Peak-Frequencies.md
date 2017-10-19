We use the following procedure to find the sample specific peaks and then create the peak frequencies of each cell or peak type. 

### Down-Sampling
To compare peak frequencies across cell types, the number of samples should be the same in all cell lines. Find the cell type with the smallest number of samples (e.g. X samples), then choose the first X samples from the other cell types. Find the within cell type consensus peaks according to the procedure in the "Generating the Consensus Peak Frequencies" wiki.


#### Unify bed intervals for all bed files
Create a bash file with the following code:
```
#!/bin/bash
Files=$2
echo $Files
for i in $Files/*
do
name=$(basename $i)
bedtools intersect -a $1  -b $i -u > $3/$name
done
```
Where $1 is the consensus peaks file, $2 is the directory of the input files, and $3 is the output directory. Do this for the all cell and peak types. (We saved this bash script in the "get_hits.sh" file under utils.

#### Find the Cell Type Specific Frequencies for the Common Peaks
````
bedtools intersect -c -a universal.consensus.peaks.bed -b $1/* > Cell_M_ac.common.counts.bed
bedtools intersect -c -a universal.consensus.peaks.bed -b $2/* > Cell_N_ac.common.counts.bed
bedtools intersect -c -a universal.consensus.peaks.bed -b $3/* > Cell_T_ac.common.counts.bed
bedtools intersect -c -a universal.consensus.peaks.bed -b $4/* > Cell_N_me.common.counts.bed
bedtools intersect -c -a universal.consensus.peaks.bed -b $5/* > Cell_T_me.common.counts.bed
````
Where 1$ is the directory for the M_ac bed files, $2 & $4 for N, $3 & $5 for T.
