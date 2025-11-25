################################################################################
#                                                                              #
#                        Competing risks model using ACBMW                     #
#                                                                              #
################################################################################

rm(list = ls())

## Competing risk data
t <- c(11,	35,	49,	170,	329,	381,	708,	958,	1062,	1167,	1594,	1925,	1990,	2223,	2327,	2400,	2451,	2471,	2551,	2565,	2568,	2694,	2702,	2761,	2831,	3034,	3059,	3112,	3214,	3478,	3504,	4329,	6367,	6976,	7846,	13403)/1000
del <- c(2,	2,	2,	2,	2, 2,	2,	2,	2,	1,	2,	1,	1,	1,	2,	1,	2,	1,	1,	0,	1,	1,	2,	2,	2,	1,	2,	1,	1,	1,	1,	1,	0,	1,	1,	0)

t12 <- c(11,	35,	49,	170,	329,	381,	708,	958,	1062,	1167,	1594,	1925,	1990,	2223,	2327,	2400,	2451,	2471,	2551,	2568,	2694,	2702,	2761,	2831,	3034,	3059,	3112,	3214,	3478,	3504,	4329,	6976,	7846)/1000
n <- length(t)
n3 <- 3
n1 <- 17; n2 <- 16
m <- 33

zz <- t
z <- t
#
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

## The log likelihood function
ll <- function(alpha1, alpha2, alpha3, beta, lambda){
  m*log(alpha1+alpha2+alpha3) - m*log(alpha1+alpha2) + n1*log(alpha1) + n2*log(alpha2) + (beta-1)*sum(log(t12)) +  sum(log(beta+lambda*t12)) + lambda*sum(t12) - (alpha1+ alpha2 + alpha3)*sum(t^beta*exp(lambda*t))
}


## number of iteration for EM algorithm
l <- 0

## Declaration of variables that used to define the convergence criteria of EM algorithm
old.ll <- 0.1
new.ll <- 0
ratio <- 0.2 

# Initial guess of parameters
alpha11 = 0.1142546; alpha22 = 0.1142546; alpha33 = 0.1142546; beta11 = 0.93620870; lambda11 =  0.02786941
ini = lambda11
Ini.guess <- c(alpha11, alpha22, alpha33, beta11, lambda11)


while(ratio > 1e-8)  # start while loop for EM Algorithm
{
  
  
  Exp <- function(u3)
  {
    (alpha11 + alpha22 + alpha33)*(u3^beta11)*(beta11 + lambda11*u3)*exp(lambda11*u3 - (alpha11 + alpha22 + alpha33)*(u3^beta11)*exp(lambda11*u3))
  }
  z <- integrate(f = Exp, lower = 0, upper = Inf)$value
  #Exp <- function(t)
  #{
  #(alpha11 + alpha22 + alpha33)*(1/t)*((-log(t))^beta11)*(beta11 - lambda11*log(t))*(t^(-lambda11))*exp(-(alpha11 + alpha22 + alpha33)*((-log(t))^beta11)*(t^(-lambda11)))
  #}
  #z <- integrate(f = Exp, lower = 0, upper = 1)$value
  
  
  #n3 <- round((n1 + n2)*alpha33/(alpha11 + alpha22), digits = 0)
  #n3 <- as.integer((n1 + n2)*alpha33/(alpha11 + alpha22))
  n3 <- (n1 + n2)*(alpha33/(alpha11 + alpha22))
  ############### two dimensional optimization technique #######################  
  prof_ll <- function(par= c(par[1], par[2])){
    par11 <- n1/(n3*(z^par[1])*exp(par[2]*z) + sum((t^par[1])*exp(par[2]*t)))
    par22 <- n2/(n3*(z^par[1])*exp(par[2]*z) + sum((t^par[1])*exp(par[2]*t)))
    par33 <- n3/(n3*(z^par[1])*exp(par[2]*z) + sum((t^par[1])*exp(par[2]*t)))
    
    a <- n1*log(par11) + n2*log(par22) + n3*log(par33)
    b <- (par11 + par22 + par33)*sum((t^par[1])*exp(par[2]*t))
    c <- (par[1]-1)*(n3*log(z) + sum(log(t12))) + n3*log(par[1] + par[2]*z) + sum(log(par[1]+par[2]*t12))  + par[2]*(n3*z + sum(t12))
    return(-(a - b + c))
  }
  
  fsol <- optim(par=c(beta11,lambda11), fn = prof_ll, method = "L-BFGS-B", lower = c(0,0))
  sol <- fsol$par
  
  #fsol <- nlm(f = prof_ll, p = c(beta11, lambda11))
  #sol <- matrix(fsol$estimate, nrow = 1, ncol = 2)
  
  beta11 <- sol[1]
  lambda11 <- sol[2] 
  alpha11 <- n1/(n3*(z^beta11)*exp(lambda11*z) + sum((t^beta11)*exp(lambda11*t)))
  alpha22 <- n2/(n3*(z^beta11)*exp(lambda11*z) + sum((t^beta11)*exp(lambda11*t)))
  alpha33 <- n3/(n3*(z^beta11)*exp(lambda11*z) + sum((t^beta11)*exp(lambda11*t)))
  
  new.ll = ll(alpha11,alpha22,alpha33,beta11,lambda11)
  ratio <- abs((new.ll-old.ll)/old.ll)
  old.ll <- new.ll
  l <- l + 1
  print(c(alpha11, alpha22, alpha33, beta11, lambda11))
} 

##GoF for min(X1,x2)
cdf3 <- function(x)
{
  1- exp(-(alpha11+alpha22+alpha33)*(x^beta11)*exp(lambda11*x))
}
aa3 = ks.test(zz,cdf3, alternative = "two.sided", exact = NULL)
ks3 <- c(aa3$statistic, aa3$p.value)
