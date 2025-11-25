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

## MLEs of the unknown parameters
alpha1 = 0.1423824; alpha2 = 0.1004008; alpha3 = 0.1258182; beta = 2.0620539; lambda = 0.2741936

## GoF for Y1
cdf1 <- function(x)
{
  alpha <- alpha1 + alpha2 + alpha3
  c <- alpha/(alpha1+alpha2)
  1- c*exp(-(alpha1+alpha3)*(x^beta)*exp(lambda*x)) + (alpha3/(alpha1+alpha2))*exp(-alpha*(x^beta)*exp(lambda*x))
}
aa1 = ks.test(y1,cdf1, alternative = "two.sided", exact = NULL)
ks1 <- c(aa1$statistic, aa1$p.value)


##GoF for Y2
cdf2 <- function(x)
{
  alpha <- alpha1 + alpha2 + alpha3
  c <- alpha/(alpha1+alpha2)
  1- c*exp(-(alpha2+alpha3)*(x^beta)*exp(lambda*x)) + (alpha3/(alpha1+alpha2))*exp(-alpha*(x^beta)*exp(lambda*x))
}
aa2 = ks.test(y2, cdf2, alternative = "two.sided", exact = NULL)
ks2 <- c(aa2$statistic, aa2$p.value)

##GoF for min(Y1,Y2)
cdf3 <- function(x)
{
  1- exp(-(alpha1+alpha2+alpha3)*(x^beta)*exp(lambda*x))
}
aa3 = ks.test(z,cdf3, alternative = "two.sided", exact = NULL)
ks3 <- c(aa3$statistic, aa3$p.value)


KS <- rbind(ks1, ks2, ks3)
colnames(KS)<-c("KS-distance","p-value")
KS



#------------------------------------------------------------------------------------------------------------------------
# __________________________________________________________________
## KS Plot
##plot of y1
#attach(mtcars)
#par(mfrow=c(2,3))
ax1=0
df1 <- cdf1(y1[order(y1)])
for(i in 1:n){ax1[i] = i/n}
matplot(y1[order(y1)],ax1, type = "s", xlab = "X1",lwd = 1.5, ylab = " Distribution Function", main = " KS plot of Y1", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(y1[order(y1)],df1, type = "l", col="red", lty = 2, lwd =2)
legend("topleft",legend=c(expression("Empirical CDF" , "CDF" )),
       col=c("black", "red"),lty= c(1,2),lwd = c(1.5,2), cex=1.5,inset = .05, box.lwd = 0, box.lty = 0,seg.len = 3)
##plot of y2
ax2=0
df2 <- cdf2(y2[order(y2)])
for(i in 1:n){ax2[i] = i/n}
matplot(y2[order(y2)],ax2, type = "s", xlab = "X2",lwd = 1.5, ylab = " Distribution Function", main = " KS plot of Y2", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(y2[order(y2)],df2, type = "l", col="red", lty = 2, lwd =2)
legend("topleft",legend=c(expression("Empirical CDF" , "CDF" )),
       col=c("black", "red"),lty= c(1,2),lwd = c(1,2), cex=1.5, inset = .05, box.lwd = 0, box.lty = 0, seg.len = 3)
##plot of min(X1,X2)
ax3=0
df3 <- cdf3(z[order(z)])
for(i in 1:n){ax3[i] = i/n}
matplot(z[order(z)],ax3, type = "s", xlab = "min(X1, X2)",lwd = 1.5, ylab = " Distribution Function", main = " KS plot of min(Y1, Y2)", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
matlines(z[order(z)],df3, type = "l", col="red", lty = 2, lwd =2)
legend("topleft",legend=c(expression("Empirical CDF" , "CDF" )),
       col=c("black", "red"),lty= c(1,2),lwd = c(1,2), cex=1.5,inset = .05, box.lwd = 0, box.lty = 0, seg.len = 3)



# P-P Plot
p =0
x1.or <- y1[order(y1)]
for (i in 1:n) 
{
  p[i] = i/(n+1)
}
plot(p,cdf1(x1.or), col = "red", lwd =2, xlab = "P", ylab = "P", main = "P-P plot for Y1", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
lines(c(0,1), c(0,1))

p =0
x2.or <- y2[order(y2)]
for (i in 1:n) 
{
  p[i] = i/(n+1)
}
plot(p,cdf2(x2.or), col = "red", lwd =2, xlab = "P", ylab = "P", main = "P-P plot for Y2", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
lines(c(0,1), c(0,1))

p =0
z.or <- z[order(z)]
for (i in 1:n) 
{
  p[i] = i/(n+1)
}
plot(p,cdf3(z.or), col = "red", lwd =2, xlab = "P", ylab = "P", main = "P-P plot for min(Y1,Y2)", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
lines(c(0,1), c(0,1))
