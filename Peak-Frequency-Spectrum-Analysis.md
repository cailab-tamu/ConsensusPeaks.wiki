#### Down-Sampling
To compare peak frequencies across cell types, the number of samples should be the same in all cell lines. Find the cell type with the smallest number of samples (e.g. X samples), then choose the first X samples from the other cell types. 

#### Find the Common Peak Intervals Between All Cell Types
Use bedtools to merge the consensus peaks of all cell types:
````
cat Cell_M.consensus.bed Cell_N.consensus.bed Cell_T.consensus.bed > all.consensus.bed
sort -k 1,1 -k2,2n all.consensus.bed > all.consensus.sorted.bed
bedtools merge -i all.consensus.sorted.bed > M_N_T.consensus.merged.bed
````


