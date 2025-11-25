################################################################################
#                                                                              #
#  Failure times (in days) of motors A and B modeling by ACBMW model           #
#                                                                              #
################################################################################


rm(list = ls(all = TRUE))

## Failure times (in days) of motors A and B
x1 <- c(102,	84,	88,	156,	148,	139,	245,	235,	220,	207,	250,	212,	213, 220, 243, 300, 257, 263)
x2 <- c(65,	148,	202,	121,	123,	150,	156,	172,	192,	214,	212,	220,	265, 275, 300, 248, 330, 350)

y1 <- (x1 - 50)/100
y2 <- (x2 - 50)/100
n <- length(y1)
z <- pmin(y1, y2)

# Scatter plot of the MFT
x <- matrix(c(x1,x2),ncol=2,nrow=n)
plot(x1, x2, col = "blue", lwd = "2", xlab = "Y1", ylab = "Y2", xlim = c(50, 350), ylim = c(50, 350),  cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
lines(c(0, 400), c(0, 400), type = "l", col = "red", lwd = "1.5")

## Total time test (TTT) plot for y1
yy1 = 0; TTT11 = 0; ax1 = 0; TTT1 = 0
asc1 <- y1[order(y1)]
for(i in 1:n)
{
  ax1[i] = i/n
  TTT1[i] = TTT11 + (n-i+1)*(asc1[i]-yy1)
  yy1 = asc1[i]
  TTT11 = TTT1[i]
}
TTT1
ax1
matplot(c(0,1), c(0,1), type = "l",lty = 2, lwd = 2, xlab = "i/n", ylab = "Scaled TTT", col = "black", main = "TTT plot for Motor A", , cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(ax1, TTT1/TTT1[n], type ="l",lty =1,lwd=2, col = "red")
legend("bottomright",legend=c(expression("scaled TTT" , "Reference line" )),
       col=c("red", "black"),lty= c(1,2),lwd = c(2,2), cex=1.5,seg.len=3,inset = .05, box.lwd = 0, box.lty = 0)

##Total time test (TTT) plot for y2
yy2 = 0; TTT12 = 0; ax2 = 0; TTT2 = 0
asc2 <- y2[order(y2)]
for(i in 1:n)
{
  ax2[i]=i/n
  TTT2[i] = TTT12+(n-i+1)*(asc2[i]-yy2)
  yy2=asc2[i]
  TTT12 = TTT2[i]
}
TTT2
ax2
matplot(c(0,1), c(0,1), type = "l",lty =2, lwd=2, xlab = "i/n", ylab = " Scaled TTT", col = "black",, main = "TTT plot for Motor B",, cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(ax2, TTT2/TTT2[n], type ="l",lty =1,lwd=2, col = "red")
legend("bottomright",legend=c(expression("scaled TTT" , "Reference line" )),
       col=c("red", "black"),lty= c(1,2),lwd = c(2,2),seg.len=3, cex=1.5,pt.cex=2,inset = .05, box.lwd = 0, box.lty = 0)

##Total time test (TTT) plot for min(y1,y2)
y3=0; TTT13=0; ax3=0; TTT3=0
z = pmin(y1,y2)
asc3 <- z[order(z)]
for(i in 1:n)
{
  ax3[i]=i/n
  TTT3[i] = TTT13+(n-i+1)*(asc3[i]-y3)
  y3=asc3[i]
  TTT13 = TTT3[i]
}
TTT3
ax3
matplot(c(0,1), c(0,1), type = "l",lty =2, lwd=2, xlab = "i/n", ylab = " Scaled TTT", col = "black",, main = "TTT plot for min(Y1, Y2)",, cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(ax3, TTT3/TTT3[n], type ="l",lty =1,lwd=2, col = "red")
legend("bottomright",legend=c(expression("scaled TTT" , "Reference line" )),
       col=c("red", "black"),lty= c(1,2),lwd = c(2,2),seg.len=3, cex=1.5,pt.cex=2,inset = .05, box.lwd = 0, box.lty = 0)

