## Generating consensus Peak Frequencies

#### Change Bigbed to Bed

Create a bash file with the following code

```
#!/bin/bash
Files=$1
echo $Files
for i in $Files/*
do
name=$(basename $i)
bigBedToBed $i $2/$name.bed
done
```

Where $1 is the directory of the input files and $2 is the output directory


#### Concatenate all bed files into one bed
```
cat $1/* > $2/all.bed
```
Where $1 is the directory of the input files and $2 is the output directory

#### Sort the concatenated bed file
```
sort -k 1,1 -k2,2n all.bed > all.sorted.bed
```
#### Merge intervals
```
bedtools merge -i all.sorted.bed > all.merged.bed
```
#### Filter out blacklist intervals
```
bedtools intersect -v -a all.merged.bed -b blacklist.bed > all.merged.filtered.bed
```
#### Unify bed intervals for all bed files
Create a bash file with the following code:
```
#!/bin/bash
Files=$1
echo $Files
for i in $Files/*
do
name=$(basename $i)
bedtools intersect -a all.merged.filtered.bed  -b $i -u > $2/$name
done
```
Where $1 directory of the input files and $2 is the output directory

#### Compute the consensus Peak Frequencies
```
bedtools intersect -c -a all.merged.filtered.bed -b $1/* > all.merged.filtered.counts.bed
```
Where $1 directory of the input files and $2 is the output directory




