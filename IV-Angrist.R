# Does education increase wages?

dat <- read.table("asciiqob.txt")
colnames(dat) <- c("lwklywge", "educ", "yob", "qob", "pob")

#Let's see if OLS does the trick
ols <- lm(lwklywge ~ educ + as.factor(yob) + as.factor(pob), data = dat)
summary(ols)

#Using only one instrument QoB = 4

#MANUAL 2SLS ########################################################
#First stage
fs <- lm(educ ~ I(qob == 4) + as.factor(yob) + as.factor(pob), data = dat)

#Check relevance
summary(fs)

#Second stage
dat$dhat = predict(fs)
ss <- lm(lwklywge ~ dhat + as.factor(yob) + as.factor(pob), data = dat)

#Estimate from regression (DO NOT USE SE ESTIMATES FROM ss object)
coef(ss)[2]

# FROM FIRST PRINCIPLES ###################################################
# See slide 9

partial_out_qr <- function(A, X) {
  X <- as.matrix(X)
  qr.resid(qr(X), A)
}

tildeY <- partial_out_qr(dat$lwklywge, cbind(1, X))
tildeD <- partial_out_qr(dat$educ, cbind(1, X))
tildeZ1 <- partial_out_qr(
  1 * as.matrix(dat$qob == 4),
  cbind(1, X)
)

#Same as above!!
tau.hat = cov(tildeY, tildeZ1) / cov(tildeD, tildeZ1)
tau.hat

#We can compute SE(educ_{IV}) using asymptotic theory
G.hat = 1 / n * t(tildeZ1) %*% tildeD
u.hat = tildeY - tildeD %*% tau.hat
Phi.hat = mean(u.hat^2 * tildeZ1 * tildeZ1)
V = solve(n * t(G.hat) %*% solve(Phi.hat) %*% G.hat)
se.tau = sqrt(V) #This is same as below

#With a package (these standard errors are 'correct')
#install.packages("ivreg")
iv.model <- ivreg::ivreg(
  lwklywge ~ educ +
    factor(yob) +
    factor(pob) |
    I(qob == 4) + factor(yob) + factor(pob),
  data = dat
)
#Notice that coefficient here is the same as we did above
summary(iv.model)

#Let's try overidentified scenario where we have three instruments
#QoB = 1, 2, 3 (not 4 because we need to reserve rank)

#Doing things manually again

#First stage
fs2 <- lm(
  educ ~ I(qob == 1) +
    I(qob == 2) +
    I(qob == 3) +
    as.factor(yob) +
    as.factor(pob),
  data = dat
)

#Check relevance
summary(fs2)

#Second stage
dat$dhat = predict(fs2)
ss2 <- lm(lwklywge ~ dhat + as.factor(yob) + as.factor(pob), data = dat)

#Estimate from regression (DO NOT USE SE ESTIMATES FROM ss object)
coef(ss2)[2]

#Using IVREG #############################################################
iv.model2 <- ivreg::ivreg(
  lwklywge ~ educ +
    factor(yob) +
    factor(pob) |
    factor(qob) + factor(yob) + factor(pob),
  data = dat
)
#Notice that coefficient here is the same as we did above
summary(iv.model2)

#Diagnostic tests
#Weak-Instruments: H_0: Instruments have no first-stage explanatory power
#Wu-Hausman: H_0: OLS and IV effects are the same
#Sargan Overidentification Test: All instruments satisfy exclusion
