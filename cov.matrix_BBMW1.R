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
