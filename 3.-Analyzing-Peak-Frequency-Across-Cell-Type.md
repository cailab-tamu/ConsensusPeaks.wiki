After generating the peak counts for each cell type, we ran the following analysis to identify the differences in peak counts between cell types.

### Side-by-side Histograms 
We first generated the side-by-side frequency bar plot for H3K27ac peaks for all three cell types. We Only considered the peaks that are common between the 3 cell types. That is, all 3 cell types should have at least one sample having the peak. 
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

We then created the histogram of peaks that are only found in one or two cell types:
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

We repeated the process for H3K4me1 peaks:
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

### Pairwise Scatter Plots
We also used scatter plots to produce a pairwise comparison between cell types. For H3K27ac we created the following three plots: 

#### Cell N counts vs Cell M counts
````
p1 = M_N_counts = data.frame(M = M_ac[,4],N=  N_ac[,4])
ggplot(M_N_counts, aes(x=M, y=N)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
geom_smooth(method=lm)  + # Add linear regression line 
labs(x = "M Cell Peak Frequency", y = "N Cell Peak Frequency", title = "H3K27ac")
````

#### Cell T counts vs Cell M counts:
````
p2 = M_T_counts = data.frame(M = M_ac[,4],T=  T_ac[,4])
ggplot(M_T_counts, aes(x=M, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "M Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K27ac")
````


#### Cell T counts vs Cell N counts:
````
p3 = N_T_counts = data.frame(N = N_ac[,4],T=  T_ac[,4])
ggplot(N_T_counts, aes(x=N, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "N Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K27ac")
````

#### For H3K4me1 we created one plot for Cell T vs Cell N:
````
p4 = N_T_counts = data.frame(N = N_me[,4],T=  T_me[,4])
ggplot(N_T_counts, aes(x=N, y=T)) +
  geom_point(shape=19,      # Use solid circles
             alpha=1/4) +     # 1/4 opacity
  geom_smooth(method=lm)  + # Add linear regression line 
  labs(x = "N Cell Peak Frequency", y = "T Cell Peak Frequency", title = "H3K4me1")

````


