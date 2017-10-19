You can generate Consensus Peaks for any cell type or peak type using this procedures. In our analysis we used this procedure to create consensus peaks for the combination of all cell types and peaks types. In the bed merge step, we extended each peak by 1000nt which helped the number of peaks to converge at ~14,600. We call these the universal consensus peaks.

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
bedtools merge -d 1000 -i all.sorted.bed > all.merged.bed
```
#### Filter out blacklist intervals
```
bedtools intersect -v -a all.merged.bed -b blacklist.bed > all.merged.filtered.bed
```

#### Converting Chromosome names to Chromosome Numbers
If needed, you can convert the chromosome numbers from "chr##" to "##" using the following R script:
```
N = read.table("all.merged.counts.bed", stringsAsFactors = FALSE)
for( i in 1:22){
  chr = paste("chr",i,sep = "")
  N[N[,1] == chr,1] = as.character(i)
}
N[N[,1] == "chrX",1] = "23"
N[N[,1] == "chrY",1] = "24"
N[N[,1] == "chrMt",1] = "25"

write.table(x = N, file = "all.merged.counts.updated.bed", quote = FALSE, row.names = FALSE, col.names = FALSE)
```


