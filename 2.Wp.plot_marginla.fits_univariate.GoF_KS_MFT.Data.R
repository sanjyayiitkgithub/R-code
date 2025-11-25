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

## WPP plot for z = min(X1, X2)
z.order <- z[order(z)]
t3 <- log(z.order)
y3 = 0 
for(i in 1:n)
{
  y3[i] = log(-log(1 - i/(n+1)))
}

smoothingSpline = smooth.spline(t3, y3, spar=0.6)
plot(t3,y3, col = "blue", lwd = 2, main = "WP plot for min(Y1, Y2)", cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
lines(smoothingSpline, col = "red", lwd =2)

#  Linear regression fit to the marginal for z = min(Y1, Y2) by WP plot
fit.min <- lm(y3 ~ t3+ exp(t3))
summary(fit.min)

#  Non linear regression fit to the marginal for z = min(x1, X2) by WPP plot
model3 <- nls(y3 ~ a + b*t3+ c*exp(t3), start = list(a=1,b=1,c=1))
summary(model3)
# Initial guess
Ini3 <- c(exp(as.numeric(fit.min$coefficients)[1]), as.numeric(fit.min$coefficients)[2], as.numeric(fit.min$coefficients)[3])
Ini3

pdf.min <- function(par){
  alpha <- par[1]; beta <- par[2]; lambda <- par[3]
  a <- sum(log(alpha) + (beta-1)*log(z) + log(beta+lambda*z) + lambda*z - alpha*z^beta*exp(lambda*z))
  return(-a)
}
sol <- optim(Ini3, fn = pdf.min, method = "Nelder-Mead")

alpha11 <- sol$par[1]; beta11 <- sol$par[2]; lambda11 <- sol$par[3]
##GoF for min(X1,x2)
cdf3 <- function(x)
{
  1- exp(-(alpha11)*(x^beta11)*exp(lambda11*x))
}
aa3 = ks.test(z,cdf3, alternative = "two.sided", exact = NULL)
ks3 <- c(aa3$statistic, aa3$p.value)
c(alpha11, beta11, lambda11)
ks3
