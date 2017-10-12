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

#### Find the Cell Type Specific Frequencies for the Common Peaks
````
bedtools intersect -c -a M_N_T.common.bed -b Cell_M.consensus.bed > Cell_M.common.counts.bed
bedtools intersect -c -a M_N_T.common.bed -b Cell_N.consensus.bed > Cell_N.common.counts.bed
bedtools intersect -c -a M_N_T.common.bed -b Cell_T.consensus.bed > Cell_T.common.counts.bed
````


