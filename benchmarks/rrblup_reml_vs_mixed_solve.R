# Run from the package root: 1,120 x 4,000 fit_rrblup() vs rrBLUP::mixed.solve() (SPEC-0035 item 3)
pkgload::load_all(quiet = TRUE); library(rrBLUP)
set.seed(1); n<-1120; m<-4000
Z<-matrix(rbinom(n*m,2,.4)-.8,n,m); y<-drop(Z[,sample(m,200)]%*%rnorm(200,sd=.3))+rnorm(n,sd=2)
t1<-system.time(r<-mixed.solve(y,Z=Z)); t2<-system.time(f<-fit_rrblup(y,Z))
print(rbind(mixed.solve=t1[1:3], fit_rrblup=t2[1:3]))
cat("rel Vu", abs(f$Vu-r$Vu)/r$Vu, "u", max(abs(f$u-r$u))/max(abs(r$u)), "\n")
