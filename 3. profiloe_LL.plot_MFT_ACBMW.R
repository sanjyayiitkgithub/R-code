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

# Sample points in the regions Y1 < Y2 and Y1 < Y2 
count11 <- 0; count22 <- 0
y11 <- 0; y12 <- 0
y21 <- 0; y22 <- 0

for(i in 1:n)
{
  if(y1[i] < y2[i])
  {
    count11 = count11 + 1
    y11[count11] = y1[i]
    y12[count11] = y2[i]
  }
  else
  {
    count22 = count22 + 1
    y21[count22] = y1[i]
    y22[count22] = y2[i]
  }
}
n1 = count11; n2 = count22

# MLEs of the unknown parameters
alpha1 = 0.14031081; alpha2 = 0.09859296; alpha3 = 0.09824947; beta = 1.86221738; lambda = 0.38499124

## The log-likelihood function
fun <- function(par1, par2, par3, par4, par5)
{
  a <- n*log(par1 + par2 + par3) - n*log(par1 + par2) + n1*log(par1) + n1*log(par2 + par3) + n2*log(par1 + par3) + n2*log(par2)
  b <- (par4-1)*sum(log(y1) + log(y2)) + sum(log(par4 + par5*y1)) + sum(log(par4 + par5*y2)) + par5*sum(y1 + y2)
  c  <- - par1*sum((y1^par4)*exp(par5*y1)) - par2*sum((y2^par4)*exp(par5*y2)) - par3*(sum((y12^par4)*exp(par5*y12)) + sum((y21^par4)*exp(par5*y21)))
  return(a + b + c)
}

## Profile log likelihood plot for alpha1
par1 <- seq(0.005, 0.5,0.0001)
yy1  = 0
for (j in 1:length(par1)) 
{
  yy1[j] = fun(par1[j], alpha2, alpha3, beta, lambda)
}

plot(par1, yy1, type = "l", col = "blue", xlab = expression(paste(,alpha,"1")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "1")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)

## Profile log likelihood plot for alpha2
par2 <- seq(0, 0.5, 0.001)
yy2  = 0
for (j in 1:length(par2)) 
{
  yy2[j] = fun(alpha1, par2[j], alpha3, beta, lambda)
}

plot(par2, yy2, type = "l", col = "blue", xlab = expression(paste(,alpha, "2")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "2")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)

## Profile log likelihood plot for alpha3
par3 <- seq(0, 0.3, 0.001)
y3  = 0
for (j in 1:length(par3)) 
{
  y3[j] = fun(alpha1, alpha2, par3[j], beta, lambda)
}

plot(par3, y3, type = "l", col = "blue", xlab = expression(paste(,alpha, "3")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "3")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)


## Profile log likelihood plot for beta
par4 <- seq(0.5, 2.5, 0.001)
y4  = 0
for (j in 1:length(par4)) 
{
  y4[j] = fun(alpha1, alpha2, alpha3, par4[j], lambda)
}

plot(par4, y4, type = "l", col = "blue", xlab = expression(beta), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , beta,)), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)

## Profile log likelihood plot for lambda
par5 <- seq(0.1, 0.5, 0.001)
y5  = 0
for (j in 1:length(par5)) 
{
  y5[j] = fun(alpha1, alpha2, alpha3, beta, par5[j])
}

plot(par5, y5, type = "l", col = "blue", xlab = expression(lambda), ylab = "profile_LL", lwd = 2, main =  expression(paste("Profile LL plot of " , lambda,)), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)

attach(mtcars)
par(mfrow=c(2,3))
plot(par1, yy1, type = "l", col = "blue", xlab = expression(paste(,alpha,"1")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "1")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
plot(par2, yy2, type = "l", col = "blue", xlab = expression(paste(,alpha, "2")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "2")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
plot(par3, y3, type = "l", col = "blue", xlab = expression(paste(,alpha, "3")), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , alpha, "3")), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
plot(par4, y4, type = "l", col = "blue", xlab = expression(beta), ylab = "profile_LL", lwd = 2, main = expression(paste("Profile LL plot of " , beta,)), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
plot(par5, y5, type = "l", col = "blue", xlab = expression(lambda), ylab = "profile_LL", lwd = 2, main =  expression(paste("Profile LL plot of " , lambda,)), cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)

