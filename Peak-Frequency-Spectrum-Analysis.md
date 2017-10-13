### PFS Analysis Across Cell Types
#### Down-Sampling
To compare peak frequencies across cell types, the number of samples should be the same in all cell lines. Find the cell type with the smallest number of samples (e.g. X samples), then choose the first X samples from the other cell types. Find the within cell type consensus peaks according to the procedure in the "Generating the Consensus Peak Frequencies" wiki.

#### Merge the Peaks Between All Cell Types
Use bedtools to merge the consensus peaks of all cell types:
````
cat Cell_M.consensus.bed Cell_N.consensus.bed Cell_T.consensus.bed > all.consensus.bed
sort -k 1,1 -k2,2n all.consensus.bed > all.consensus.sorted.bed
bedtools merge -i all.consensus.sorted.bed > M_N_T.consensus.merged.bed
````


#### Find The Common Peaks Between All Cell Types
Use bedtools intersect to find the peaks that exist in all cell types concurrently:
````
bedtools intersect -u -a M_N_T.consensus.merged.bed -b Cell_M.consensus.bed > M_only.bed
bedtools intersect -u -a M_only.bed -b Cell_N.consensus.bed > M_N_only.bed
bedtools intersect -u -a M_N_only.bed -b Cell_T.consensus.bed > M_N_T.common.bed
rm M_only.bed M_N_only.bed
````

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
Where $1 directory of the input files and $2 is the output directory. Do this for the 3 cell types.

#### Find the Cell Type Specific Frequencies for the Common Peaks
````
bedtools intersect -c -a M_N_T.common.bed -b $1/* > Cell_M.common.counts.bed
bedtools intersect -c -a M_N_T.common.bed -b $2/* > Cell_N.common.counts.bed
bedtools intersect -c -a M_N_T.common.bed -b $3/* > Cell_T.common.counts.bed
````
Where 1$ is the directory for the M bed files, $2 for N, $3 for T.

##### Comparing Peak Frequencies Across Cell Types:
In R, use the following code to produce the side-by-side frequency bar plot:
````
M_ac = read.table("Cell_M_common.counts.bed")
N_ac = read.table("Cell_N_common.counts.bed")
T_ac = read.table("Cell_T_common.counts.bed")

hist_M_ac = hist(M_ac[,4],breaks = 15)
hist_N_ac = hist(N_ac[,4],breaks = 15)
hist_T_ac = hist(T_ac[,4],breaks = 15)


ac_counts = rbind(hist_M_ac$counts,hist_N_ac$counts, hist_T_ac$counts)

ac_freq = ac_counts/nrow(M_ac)
rownames(ac_freq) = c("M", "N", "T")
colnames(ac_freq) = paste(round(hist_M_ac$mids/145*100), rep("%", 15))
barplot(ac_freq, beside=T,  main="H3K27ac", col=gray.colors(3), ylim=c(0,0.4) ,cex.axis = 0.8, cex.names = 0.8)
legend("topright", legend=rownames(ac_freq), fill=gray.colors(3), cex=0.75)
`````

##### Finding Top Shared Peaks within Samples
````
Top_M_ac = M_ac[M_ac[,4]>(147*0.9),1:3]
Top_N_ac = N_ac[N_ac[,4]>(147*0.9),1:3]
Top_T_ac = T_ac[T_ac[,4]>(147*0.9),1:3]

Top_N_me = N_me[N_me[,4]>(110*0.9),1:3]
Top_T_me = T_me[T_me[,4]>(110*0.9),1:3]


write.table(file = "Top_Shared_M_ac", Top_M_ac, quote = F, row.names = F, col.names = F)
write.table(file = "res/Top_Shared_N_ac", Top_N_ac, quote = F, row.names = F, col.names = F)
write.table(file = "res/Top_Shared_T_ac", Top_T_ac, quote = F, row.names = F, col.names = F)
write.table(file = "res/Top_Shared_N_me", Top_N_me, quote = F, row.names = F, col.names = F)
write.table(file = "res/Top_Shared_T_me", Top_T_me, quote = F, row.names = F, col.names = F)
````

#### Scatter Plots for Comparing Peak Frequencies Across Cell Types
````

p1 = M_N_counts = data.frame(M = M_ac[,4],N=  N_ac[,4])
ggplot(M_N_counts, aes(x=M, y=N)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
geom_smooth(method=lm)  + # Add linear regression line 
labs(x = "M Cell Peak Frequency", y = "N Cell Peak Frequency", title = "H3K27ac")


p2 = M_T_counts = data.frame(M = M_ac[,4],T=  T_ac[,4])
ggplot(M_T_counts, aes(x=M, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "M Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K27ac")


p3 = N_T_counts = data.frame(N = N_ac[,4],T=  T_ac[,4])
ggplot(N_T_counts, aes(x=N, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "N Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K27ac")



p4 = N_T_counts = data.frame(N = N_me[,4],T=  T_me[,4])
ggplot(N_T_counts, aes(x=N, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "N Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K4me1")

````

#### Finding The Nearest Gene to Each Peak
````
gene_table=read.table("UCSC_Main_on_Human__wgEncodeGencodeBasicV20_(genome).bed", stringsAsFactors = F)


nearest_gene = cbind(rep("", nrow(M_ac)), rep(NA, nrow(M_ac)))
for( chr in unique(M_ac[,1])){
  genes = gene_table[gene_table[,1]==chr,]
  peaks = which(M_ac[,1]==chr)
  
  for( p in peaks){
    diff = genes[,2] - M_ac[p,3]
    if(sum(diff>0) == 0)
      next()
    positive = which(diff>0)
    minimum = which.min(diff[positive] )
    cg = positive[minimum]
    nearest_gene[p,1] = genes[cg,4]    
    nearest_gene[p,2] = diff[cg]    
  }
  
}
````
