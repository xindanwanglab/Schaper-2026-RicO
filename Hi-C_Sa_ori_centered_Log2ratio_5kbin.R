#read matrices
m1 = as.matrix(read.table("WT_rep2.matrix.txt"));
m2 = as.matrix(read.table("WT_rep1.matrix.txt"));


#calculate log2ratio of two matrices
log2mat = log2(m1/m2);
m = log2mat
#replace NA with 0
m[is.na(m)] = 0
#Function to trim the matrix down to min and max cut-off points
zlower = -1
zupper = 1
image_mod = function(m, zlower, zupper){
  norm_m = m
  for(i in 1:nrow(m) ){
    for (j in 1:ncol(m) ){
      if(m[i,j] >= zupper){
        norm_m[i,j] = zupper
      }
      if(m[i,j] <= zlower){
        norm_m[i,j] = zlower
      }
      if(m[i,j] < zupper & m[i,j] > zlower){
        norm_m[i,j] = m[i,j]
      }	  
    }
  }
  return(norm_m)
}

#Generate the matrix with appropriate cutoff value
n= image_mod(m, zlower, zupper)

#generate the 2by2 then 4by4 matrix
g = cbind(rbind(n,n), rbind(n,n))

#now need to cut this matrix to put ori in the middle of the map
starting_bin = 281
h = g[(starting_bin): (starting_bin + nrow(m)-1), (starting_bin): (starting_bin + nrow(m)-1)]

#plot
pdf(file="./log2Ratio_WT_rep2_to_rep1.pdf", useDingbats=FALSE)
par(pty = "s")
image(seq(0, 574, 1), seq(0, 574, 1),h, col=colorRampPalette(c("blue","white","red"))(256), zlim=c(zlower, zupper),xlab="genome position (kb)", ylab="genome position (kb)", useRaster=TRUE,axes=FALSE, xaxs="i")
axis(1, at=c(0, 139, 295, 434, 574), labels=c(1400, 2100, 0, 700, 1400))
axis(2, at=c(0, 139, 295, 434, 574), labels=c(1400, 2100, 0, 700, 1400))

box()
dev.off()



