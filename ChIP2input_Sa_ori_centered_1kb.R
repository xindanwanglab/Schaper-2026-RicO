
input1 = read.csv ("WGS_WT_rep1.csv", header=T)
input1_reorder = c(input1$Value[1400001:2874399], input1$Value[1:1399601])
input1_reorder_last = c(input1$Value[1399602:1400000])
input1_reorder_norm = input1_reorder/  ((sum(input1_reorder, input1_reorder_last)/42)  / 1e6)
input1_reorder_last_norm = input1_reorder_last/  ((sum(input1_reorder, input1_reorder_last)/42)  / 1e6)
input1_bin = colSums(matrix(input1_reorder_norm,nrow=1000))/1000
input1_bin_last = sum(input1_reorder_last_norm)/399
input1_bin_whole = c(input1_bin, input1_bin_last)


strain1 = read.csv ("anti_RicO_WT_rep1.csv", header=T)
strain1_reorder = c(strain1$Value[1400001:2874399], strain1$Value[1:1399601])
strain1_reorder_last = c(strain1$Value[1399602:1400000])
strain1_reorder_norm = strain1_reorder/  ((sum(strain1_reorder, strain1_reorder_last)/42)  / 1e6)
strain1_reorder_last_norm = strain1_reorder_last/  ((sum(strain1_reorder, strain1_reorder_last)/42)  / 1e6)
strain1_bin = colSums(matrix(strain1_reorder_norm,nrow=1000))/1000
strain1_bin_last = sum(strain1_reorder_last_norm)/399
strain1_bin_whole = c(strain1_bin, strain1_bin_last)


#plotting
plot(seq(0, 2874, 1), strain1_bin_whole/input1_bin_whole, ylim=c(0, 60), type="h", lwd=1.5, axes=FALSE, xlab="", ylab="", col="red")

axis(1, at=c(0, 700, 1474, 2174, 2874), labels=c(1400, 2100, 0, 700, 1400))
axis(2)

box()

title(ylab="ChIP/input", xlab="genome position")

dev.copy2pdf(file="ChIP_Input_anti_RicO_WT_rep1_1kbin_y60.pdf", width = 10, height = 5)








