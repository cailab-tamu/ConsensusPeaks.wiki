## PFS Analysis Across Cell Types
### Down-Sampling
To compare peak frequencies across cell types, the number of samples should be the same in all cell lines. Find the cell type with the smallest number of samples (e.g. X samples), then choose the first X samples from the other cell types. Find the within cell type consensus peaks according to the procedure in the "Generating the Consensus Peak Frequencies" wiki.

### Find Peak Counts for each Cell Type
#### Merge the Peaks Between All Cell Types
Use bedtools to merge the consensus peaks of all cell types:
````
cat Cell_M_ac.consensus.bed Cell_N_ac.consensus.bed Cell_T_ac.consensus.bed Cell_N_me.consensus.bed Cell_T_me.consensus.bed > all.consensus.bed
sort -k 1,1 -k2,2n all.consensus.bed > all.consensus.sorted.bed
bedtools merge -i all.consensus.sorted.bed > M_N_T.consensus.merged.bed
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
bedtools intersect -c -a all.common.bed -b $1/* > Cell_M_ac.common.counts.bed
bedtools intersect -c -a all.common.bed -b $2/* > Cell_N_ac.common.counts.bed
bedtools intersect -c -a all.common.bed -b $3/* > Cell_T_ac.common.counts.bed
bedtools intersect -c -a all.common.bed -b $4/* > Cell_N_me.common.counts.bed
bedtools intersect -c -a all.common.bed -b $5/* > Cell_T_me.common.counts.bed
````
Where 1$ is the directory for the M_ac bed files, $2 & $4 for N, $3 & $5 for T.

### Comparing Peak Frequencies Across Cell Types:
In R, use the following code to produce the side-by-side frequency bar plot:
````
M_ac = read.table("Cell_M_ac_counts.bed", stringsAsFactors = F)
N_ac = read.table("Cell_N_ac_counts.bed", stringsAsFactors = F)
T_ac = read.table("Cell_T_ac_counts.bed", stringsAsFactors = F)

del = M_ac[,4] == 0 | N_ac[,4] == 0 | T_ac[,4] == 0
T_ac_com = T_ac[!del,]
N_ac_com = N_ac[!del,]
M_ac_com = M_ac[!del,]

hist_M_ac_com = hist(M_ac_com[,4],breaks = 15)
hist_N_ac_com = hist(N_ac_com[,4],breaks = 15)
hist_T_ac_com = hist(T_ac_com[,4],breaks = 15)

ac_counts_com = rbind(hist_M_ac_com$counts,hist_N_ac_com$counts, hist_T_ac_com$counts)

ac_freq = ac_counts_com/nrow(M_ac)
rownames(ac_freq) = c("M", "N", "T")
colnames(ac_freq) = paste(round(hist_M_ac_com$mids/145*100), rep("%", 15))
barplot(ac_freq, beside=T,  main="H3K27ac", col=gray.colors(3), ylim=c(0,0.4) ,cex.axis = 0.8, cex.names = 0.8, xlab = "Peak Shared Between Percent Samples", ylab = "% Peaks" )
legend("topleft", legend=rownames(ac_freq), fill=gray.colors(3), cex=0.6)
````
This plots the Count Histogram of the peaks that are shared by all three cell types for H3K27ac. 

Then find histogram of peaks that are only found in one or two cell types:
````
T_ac_spec = T_ac[M_ac[,4] == 0 & N_ac[,4] == 0 & T_ac[,4] != 0,]
N_ac_spec = N_ac[M_ac[,4] == 0 & N_ac[,4] != 0 & T_ac[,4] == 0,]
M_ac_spec = M_ac[M_ac[,4] != 0 & N_ac[,4] == 0 & T_ac[,4] == 0,]

M_N_ac_spec = M_ac[M_ac[,4] != 0 & N_ac[,4] != 0 & T_ac[,4] == 0,]
M_T_ac_spec = M_ac[M_ac[,4] != 0 & N_ac[,4] == 0 & T_ac[,4] != 0,]
N_T_ac_spec = N_ac[M_ac[,4] == 0 & N_ac[,4] != 0 & T_ac[,4] != 0,]

ac_spec = c(M=nrow(M_ac_spec),N = nrow(N_ac_spec), T = nrow(T_ac_spec), NT = nrow(N_T_ac_spec), MT = nrow(M_T_ac_spec), MN = nrow(M_N_ac_spec) )
barplot(ac_spec/nrow(M_ac),ylim=c(0,0.45))
````
Repeat same process for H3K4me1
````
N_me = read.table("Cell_N_me_counts.bed",stringsAsFactors = F)
T_me = read.table("Cell_T_me_counts.bed", stringsAsFactors = F)
del = N_me[,4] == 0 | T_me[,4] == 0

T_me_com = T_me[!del, ]
N_me_com = N_me[!del, ]

hist_N_me_com = hist(N_me_com[,4],breaks = 10)
hist_T_me_com = hist(T_me_com[,4],breaks = 10)
me_counts_com = rbind(hist_N_me_com$counts, hist_T_me_com$counts)

me_freq = me_counts_com/nrow(N_me)
rownames(me_freq) = c("N", "T")
colnames(me_freq) = paste(round(hist_N_me_com$mids/110*100), rep("%", 11))
barplot(me_freq, beside=T,  main="H3K4me1", col=gray.colors(2), ylim=c(0,0.4) ,cex.axis = 0.8, cex.names = 0.8, xlab = "Peak Shared Between Percent Samples", ylab = "% Peaks" )
legend("topleft", legend=rownames(me_freq), fill=gray.colors(2), cex=0.6)

T_me_spec = T_me[del & T_me[,4] != 0,]
N_me_spec = N_me[del & N_me[,4] != 0,]
me_spec = c(N = nrow(N_me_spec), T = nrow(T_me_spec))
barplot(me_spec/nrow(N_me), ylim=c(0,0.3))
`````

##### Finding Top Shared Peaks within Samples
````
Top_M_ac = M_ac[M_ac[,4]==147,1:3]
Top_N_ac = N_ac[N_ac[,4]==147,1:3]
Top_T_ac = T_ac[T_ac[,4]==147,1:3]

Top_N_me = N_me[N_me[,4]==110,1:3]
Top_T_me = T_me[T_me[,4]==110,1:3]

write.table(file = "../../../../res/100_Top_Shared_updated_M_ac", Top_M_ac, quote = F, row.names = F, col.names = F)
write.table(file = "../../../../res/100_Top_Shared_updated_N_ac", Top_N_ac, quote = F, row.names = F, col.names = F)
write.table(file = "../../../../res/100_Top_Shared_updated_T_ac", Top_T_ac, quote = F, row.names = F, col.names = F)
write.table(file = "../../../../res/100_Top_Shared_updated_N_me", Top_N_me, quote = F, row.names = F, col.names = F)
write.table(file = "../../../../res/100_Top_Shared_updated_T_me", Top_T_me, quote = F, row.names = F, col.names = F)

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

## Analyzing Genes According to Group

Get gene list first:
````
ensembl = useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl")
gene_table = getBM(attributes=c('chromosome_name', 'start_position', 'end_position','hgnc_symbol','ensembl_gene_id'), mart = ensembl)
````


#### Comparing Peaks with Nearby Genes to Peaks that are far from Genes (distance 500Kb)
````
n_near_genes = rep(0, nrow(M_ac))
for( chr in unique(M_ac[,1])){
  genes = gene_table[paste("chr",gene_table[,1],sep="")==chr,]
  peaks = which(M_ac[,1]==chr)
  
  for( p in peaks){
    diff = abs(genes[,2] - 0.5*(M_ac[p,3]+M_ac[p,2]))
    cg = sum(diff<500000)
    n_near_genes[p] = cg
  }
}
````
The n_near_genes will store how many genes are near each peak.


#### House Keeping Gene Analysis
````
HKG_table=read.table("HK_genes.txt", stringsAsFactors = F)
HKG_info = gene_table[gene_table[,4]%in%HKG_table[,1],] 
n_near_HKG_genes = rep(0, nrow(M_ac))
for( chr in unique(M_ac[,1])){
  genes = HKG_info[paste("chr",HKG_info[,1],sep="")==chr,]
  peaks = which(M_ac[,1]==chr)
  
  for( p in peaks){
    diff = abs(genes[,2] - 0.5*(M_ac[p,3]+M_ac[p,2]))
    cg = sum(diff<500000)
    n_near_HKG_genes[p] = cg
  }
}
````
Similarly n_near_HKG_genes will return the number of house-keeping genes within 500Kb of the peak

#### Old/Young Genes:

````
gene_age = read.table("HUMAN_PPODv4_PTHR7-OrthoMCL_wagner1.0_age-time--input_protein_set1--Background_poi1-ages.txt", stringsAsFactors = F, sep='\t')
setwd('//a361-y/TERRA_1T_X/ahmads_workbench/blueprint_peaks/data/Universal_Consensus_Peaks/merged_w_1000/across_cell_types/')

ga = strsplit(gene_age[,1],split = "~")
gene_age[,1] = unlist(lapply(ga,function(x) unlist(x)[1]))


old_genes = gene_age[gene_age[,2]>500,]
young_genes = gene_age[gene_age[,2]<500,]



old_gene_info = gene_table[gene_table[,5]%in%old_genes[,1],] 
n_near_old_genes = rep(0, nrow(M_ac))
for( chr in unique(M_ac[,1])){
  genes = old_gene_info[paste("chr",old_gene_info[,1],sep="")==chr,]
  peaks = which(M_ac[,1]==chr)
  for( p in peaks){
    diff = abs(genes[,2] - 0.5*(M_ac[p,3]+M_ac[p,2]))
    cg = sum(diff<500000)
    n_near_old_genes[p] = cg
  }
}


young_gene_info = gene_table[gene_table[,5]%in%young_genes[,1],] 
n_near_young_genes = rep(0, nrow(M_ac))
for( chr in unique(M_ac[,1])){
  genes = young_gene_info[paste("chr",young_gene_info[,1],sep="")==chr,]
  peaks = which(M_ac[,1]==chr)
  
  for( p in peaks){
    diff = abs(genes[,2] - 0.5*(M_ac[p,3]+M_ac[p,2]))
    
    
    cg = sum(diff<500000)
    n_near_young_genes[p] = cg
  }
}
`````