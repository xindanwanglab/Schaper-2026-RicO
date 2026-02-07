
strain1 = read.csv ("WGS_WT_rep1.csv", header=T)
strain1_reorder = c(strain1$Value[1400001:2874399], strain1$Value[1:1395601])
strain1_reorder_last = c(strain1$Value[1395602:1400000])
strain1_reorder_norm = strain1_reorder/  ((sum(strain1_reorder, strain1_reorder_last)/42)  / 1e6)
strain1_reorder_last_norm = strain1_reorder_last/  ((sum(strain1_reorder, strain1_reorder_last)/42)  / 1e6)
strain1_bin = colSums(matrix(strain1_reorder_norm,nrow=10000))/10000
strain1_bin_last = sum(strain1_reorder_last_norm)/4399
strain1_bin_whole = c(strain1_bin, strain1_bin_last)

plot(seq(0, 287, 1), strain1_bin_whole, ylim=c(0, 30), type="l", lwd=1.5, axes=FALSE, xlab="", ylab="", col="black")

axis(1, at=c(0, 70, 147, 217, 287), labels=c(1400, 2100, 0, 700, 1400))
axis(2)

box()

title(ylab="reads per million", xlab="genome position")

dev.copy2pdf(file="WGS_WT_rep1_10kbin_y30.pdf", width = 5, height = 5)

dev.off()








