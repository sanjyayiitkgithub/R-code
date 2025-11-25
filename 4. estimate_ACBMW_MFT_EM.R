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


# number of iteration 
l <- 0

# Declaration of variables that used to define the convergence criteria of EM algorithm
est.ll <- 0
## The log-likelihood function
ll1 <- function(par1, par2, par3, par4, par5)
{
  a <- n*log(par1 + par2 + par3) - n*log(par1 + par2) + n1*log(par1) + n1*log(par2 + par3) + n2*log(par1 + par3) + n2*log(par2)
  b <- (par4-1)*sum(log(y1) + log(y2)) + sum(log(par4 + par5*y1)) + sum(log(par4 + par5*y2)) + par5*sum(y1 + y2)
  c  <- - par1*sum((y1^par4)*exp(par5*y1)) - par2*sum((y2^par4)*exp(par5*y2)) - par3*(sum((y12^par4)*exp(par5*y12)) + sum((y21^par4)*exp(par5*y21)))
  return(a + b + c)
}

# Initial guess of parameters
alpha11 = 0.02957568; alpha22 = 0.02957568; alpha33 = 0.02957568; beta11 = 0.70391139; lambda11 = 1.37462353
Initial.Guess <- c(alpha11, alpha22, alpha33, beta11, lambda11)


## The log-likelihood function
ll <- function(par = c(par[1], par[2], par[3], par[4], par[5]))
{
  a <- n*log(par[1] + par[2] + par[3]) - n*log(par[1] + par[2]) + n1*log(par[1]) + n1*log(par[2] + par[3]) + n2*log(par[1] + par[3]) + n2*log(par[2])
  b <- (par[4]-1)*sum(log(y1) + log(y2)) + sum(log(par[4] + par[5]*y1)) + sum(log(par[4] + par[5]*y2)) + par[5]*sum(y1 + y2)
  c <- sum(-par[1]*(y1^par[4])*exp(par[5]*y1)) + sum(-par[2]*(y2^par[4])*exp(par[5]*y2)) - par[3]*(sum((y12^par[4])*exp(par[5]*y12)) + sum((y21^par[4])*exp(par[5]*y21)))
  return(-(a + b + c))
}


sol1 <- optim(par=c(alpha11, alpha22, alpha33, beta11, lambda11), fn = ll, method = "Nelder-Mead")

## number of iteration for EM algorithm
l <- 0

## Declaration of variables that used to define the convergence criteria of EM algorithm
old.ll <- 0.1
new.ll <- 0
ratio <- 0.2 

# Initial guess of parameters
#alpha11 = 0.0730; alpha22 = 0.0730; alpha33 = 0.0730; beta11 = 1.5579; lambda11 =  1.8474
ini = lambda11
Ini.guess <- c(alpha11, alpha22, alpha33, beta11, lambda11)


while(ratio > 1e-8)  # start while loop for EM Algorithm
{
  u1 <- alpha22/(alpha22 + alpha33) 
  u2 <- alpha33/(alpha22 + alpha33) 
  v1 <- alpha11/(alpha11 + alpha33) 
  v2 <- alpha33/(alpha11 + alpha33) 
  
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
  
  
  n3 <- round((n1 + n2)*alpha33/(alpha11 + alpha22), digits = 0)
  #n3 <- as.integer((n1 + n2)*alpha33/(alpha11 + alpha22))
  #n3 <- (n1 + n2)*(alpha33/(alpha11 + alpha22))
  ###############  dimensional optimization technique #######################  
  prof_ll <- function(par= c(par[1], par[2])){
    par11 <- (n1 + v1*n2)/(n3*(z^par[1])*exp(par[2]*z) + sum((y1^par[1])*exp(par[2]*y1)))
    par22 <- (n1*u1 + n2)/(n3*(z^par[1])*exp(par[2]*z) + sum((y2^par[1])*exp(par[2]*y2)))
    par33 <- (n1*u2 + n2*v2 + n3)/(n3*(z^par[1])*exp(par[2]*z) + sum(y12^par[1]*exp(par[2]*y12)) + sum(y21^par[1]*exp(par[2]*y21)))
    
    a <- (n1 + v1*n2)*log(par11) - par11*(n3*(z^par[1])*exp(par[2]*z) + sum((y1^par[1])*exp(par[2]*y1))) 
    b <- (n1*u1 + n2)*log(par22) - par22*(n3*(z^par[1])*exp(par[2]*z) + sum((y2^par[1])*exp(par[2]*y2)))  
    c <- (n1*u2 + n2*v2 + n3)*log(par33) - par33*(n3*(z^par[1])*exp(par[2]*z) + sum(y12^par[1]*exp(par[2]*y12)) + sum((y21^par[1])*exp(par[2]*y21)))
    d <- (par[1]-1)*(n3*log(z) + sum(log(y1)+log(y2))) + n3*log(par[1] + par[2]*z) + sum(log(par[1]+par[2]*y1)) + sum(log(par[1]+par[2]*y2)) + par[2]*(n3*z + sum(y1 + y2))
    return(-(a + b + c + d))
  }
  
  fsol <- optim(par=c(beta11,lambda11), fn = prof_ll, method = "L-BFGS-B", lower = c(0,0))
  sol <- fsol$par
  
  #fsol <- nlm(f = prof_ll, p = c(beta11, lambda11))
  #sol <- matrix(fsol$estimate, nrow = 1, ncol = 2)
  
  beta11 <- sol[1]
  lambda11 <- sol[2] 
  alpha11 <- (n1 + v1*n2)/(n3*(z^beta11)*exp(lambda11*z) + sum((y1^beta11)*exp(lambda11*y1)))
  alpha22 <- (n1*u1 + n2)/(n3*(z^beta11)*exp(lambda11*z) + sum((y2^beta11)*exp(lambda11*y2)))
  alpha33 <- (n1*u2 + n2*v2 + n3)/(n3*(z^beta11)*exp(lambda11*z) + sum((y12^beta11)*exp(lambda11*y12)) + sum((y21^beta11)*exp(lambda11*y21)))
  
  new.ll = ll1(alpha11,alpha22,alpha33,beta11,lambda11)
  ratio <- abs((new.ll-old.ll)/old.ll)
  old.ll <- new.ll
  l <- l + 1
  print(c(alpha11, alpha22, alpha33, beta11, lambda11))
}  

# score vector U = (u1, u2, u3, u4, u5)
gu1 <- n1/alpha11 + n2/(alpha11+alpha33) - (n3*(z^beta11)*exp(lambda11*z) + sum((y1^beta11)*exp(lambda11*y1)))
gu2 <- n1/(alpha22+alpha33) + n2/alpha22 - (n3*(z^beta11)*exp(lambda11*z) + sum((y2^beta11)*exp(lambda11*y2)))
gu3 <- n1/(alpha22+alpha33) + n2/(alpha11+alpha33) + n3/alpha33 - (n3*(z^beta11)*exp(lambda11*z) + sum((y12^beta11)*exp(lambda11*y12)) + sum((y21^beta11)*exp(lambda11*y21)))

a1 <- n3*log(z) + sum(log(y1) + log(y2))  + n3*((beta11+lambda11*z)^(-1)) + sum((beta11+lambda11*y1)^(-1)) + sum((beta11+lambda11*y2)^(-1))
a2 <- -alpha11*(n3*(z^beta11)*exp(lambda11*z)*log(z) + sum((y1^beta11)*exp(lambda11*y1)*log(y1))) - alpha22*(n3*(z^beta11)*exp(lambda11*z)*log(z) + sum((y2^beta11)*exp(lambda11*y2)*log(y2)))
a3 <- -alpha33*(n3*(z^beta11)*exp(lambda11*z)*log(z) + sum((y12^beta11)*exp(lambda11*y12)*log(y12)) + sum((y21^beta11)*exp(lambda11*y21)*log(y21)))
gu4 <- a1 + a2 + a3

b1 <- n3*z + sum(y1+y2) + n3*(z*(beta11+lambda11*z)^(-1)) + sum(y1*(beta11+lambda11*y1)^(-1)) + sum(y2*(beta11+lambda11*y2)^(-1)) 
b2 <- - alpha11*(n3*(z^(beta11+1))*exp(lambda11*z) + sum((y1^(beta11+1))*exp(lambda11*y1))) - alpha22*(n3*(z^(beta11+1))*exp(lambda11*z) + sum((y2^(beta11+1))*exp(lambda11*y2))) 
b3 <- - alpha33*(sum((y12^(beta11+1))*exp(lambda11*y12)) + sum((y21^(beta11+1))*exp(lambda11*y21)) + n3*(z^(beta11+1))*exp(lambda11*z))
gu5 <- b1 + b2 + b3

gU <- matrix(c(gu1,gu2,gu3,gu4,gu5), nrow = 5, ncol = 1)
UU.tr <- gU %*% t(gU)

### Elements of negative of the Hessian Matrix
H11 <- n1/alpha11^2 + n2/(alpha11+alpha33)^2
H12 <- 0
H13 <- n2/(alpha11+alpha33)^2
H14 <- sum((y1^beta11)*exp(lambda11*y1)*log(y1)) + n3*(z^beta11)*exp(lambda11*z)*log(z)
H15 <- sum((y1^(beta11+1))*exp(lambda11*y1)) + n3*(z^(beta11+1))*exp(lambda11*z)
H22 <- n1/(alpha22+alpha33)^2 + n2/(alpha22^2) 
H23 <- n1/(alpha22+alpha33)^2
H24 <- sum((y2^beta11)*exp(lambda11*y2)*log(y2)) + n3*(z^beta11)*exp(lambda11*z)*log(z)
H25 <- sum((y2^(beta11+1))*exp(lambda11*y2)) + n3*(z^(beta11+1))*exp(lambda11*z)
H33 <- n1/(alpha22+alpha33)^2 + n2/(alpha11+alpha33)^2 + n3/alpha33^2
H34 <- sum((y12^beta11)*exp(lambda11*y12)*log(y12)) + sum((y21^beta11)*exp(lambda11*y21)*log(y21)) + n3*(z^beta11)*exp(lambda11*z)*log(z)
H35 <- sum((y12^(beta11+1))*exp(lambda11*y12)) + sum((y21^(beta11+1))*exp(lambda11*y21)) + n3*(z^(beta11+1))*exp(lambda11*z)

c11 <- sum((beta11+lambda11*y1)^(-2) + (beta11+lambda11*y2)^(-2)) + n3*((beta11+lambda11*z)^(-2))
c22 <- alpha11*(n3*(z^beta11)*exp(lambda11*z)*((log(z))^2) + sum((y1^beta11)*exp(lambda11*y1)*(log(y1))^2)) + alpha22*(n3*(z^beta11)*exp(lambda11*z)*(log(z))^2 + sum((y2^beta11)*exp(lambda11*y2)*(log(y2))^2))
c33 <- alpha33*(sum((y12^beta11)*exp(lambda11*y12)*(log(y12))^2) + sum((y21^beta11)*exp(lambda11*y21)*(log(y21))^2) + n3*(z^beta11)*exp(lambda11*z)*(log(z))^2)
H44 <- c11 + c22 + c33

d11 <- sum(y1*(beta11 + lambda11*y1)^(-2) + y2*(beta11 + lambda11*y2)^(-2)) + n3*(z*(beta11+lambda11*z)^(-2))
d22 <- alpha11*(n3*(z^(beta11+1))*exp(lambda11*z)*log(z) + sum((y1^(beta11+1))*exp(lambda11*y1)*log(y1))) + alpha22*(n3*(z^(beta11+1))*exp(lambda11*z)*log(z) + sum((y2^(beta11+1))*exp(lambda11*y2)*log(y2)))
d33 <- alpha33*(sum((y12^(beta11+1))*exp(lambda11*y12)*log(y12)) + sum((y21^(beta11+1))*exp(lambda11*y21)*log(y21)) + n3*(z^(beta11+1))*exp(lambda11*z)*log(z))
H45 <- d11 + d22 + d33

e11 <- sum(y1*y1*(beta11+lambda11*y1)^(-2) + y2*y2*(beta11+lambda11*y2)^(-2)) + n3*(z*z*(beta11+lambda11*z)^(-2))
e22 <- alpha11*(n3*(z^(beta11+2))*exp(lambda11*z) + sum((y1^(beta11+2))*exp(lambda11*y1))) + alpha22*(n3*(z^(beta11+2))*exp(lambda11*z) + sum((y2^(beta11+2))*exp(lambda11*y2))) 
e33 <- alpha33*(sum((y12^(beta11+2))*exp(lambda11*y12)) + sum((y21^(beta11+2))*exp(lambda11*y21)) + n3*(z^(beta11+2))*exp(lambda11*z))
H55 <- e11 + e22 + e33

H <- matrix(c(H11,H12,H13,H14,H15,H12,H22,H23,H24,H25,H13,H23,H33,H34,H35,H14,H24,H34,H44,H45,H15,H25,H35,H45,H55), nrow=5, ncol=5, byrow = TRUE)
Obs_F <- H-UU.tr
solve(Obs_F)


SE <- sqrt(diag(solve(Obs_F)))

## 95% Confidence Interval
conf.level <- 0.95
crit <- qnorm((1 + conf.level)/2)
CI.alpha1 <- (alpha11 + c(-1, 1) * crit * SE[1])
CI.alpha2 <- (alpha22 + c(-1, 1) * crit * SE[2])
CI.alpha3 <- (alpha33 + c(-1, 1) * crit * SE[3])
CI.beta <- (beta11  + c(-1, 1) * crit * SE[4])
CI.lambda <- (lambda11 + c(-1, 1) * crit * SE[5])

Av.LL <- c(CI.alpha1[1], CI.alpha2[1], CI.alpha3[1], CI.beta[1], CI.lambda[1])
Av.UL <- c(CI.alpha1[2], CI.alpha2[2], CI.alpha3[2], CI.beta[2], CI.lambda[2])

## 99% Confidence Interval
conf.level1 <- 0.99
crit1 <- qnorm((1 + conf.level1)/2)
CI1.alpha1 <- (alpha11 + c(-1, 1) * crit1 * SE[1])
CI1.alpha2 <- (alpha22 + c(-1, 1) * crit1 * SE[2])
CI1.alpha3 <- (alpha33 + c(-1, 1) * crit1 * SE[3])
CI1.beta <- (beta11  + c(-1, 1) * crit1 * SE[4])
CI1.lambda <- (lambda11 + c(-1, 1) * crit1 * SE[5])

Av.LL1 <- c(CI1.alpha1[1], CI1.alpha2[1], CI1.alpha3[1], CI1.beta[1], CI1.lambda[1])
Av.UL1 <- c(CI1.alpha1[2], CI1.alpha2[2], CI1.alpha3[2], CI1.beta[2], CI1.lambda[2])
# store the estimates of parameters
est.par <- c(alpha11, alpha22, alpha33, beta11, lambda11)
SE1 <- SE                # standard error of ML estimators  
ll.value <- ll1(alpha11, alpha22, alpha33, beta11, lambda11)
It = l 

result.output <- cbind(est.par, SE, Av.LL, Av.UL, Av.LL1, Av.UL1)
row.names(result.output)<-c("alpha1.hat","alpha2.hat","alpha3.hat","beta00.hat","lambda.hat")
result.output

