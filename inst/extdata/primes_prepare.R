## provide
## first 1000 prime numbers
## and prime powers in the same range
## with corresponding primitives
## (primitives currently missing for prime powers with p>50,
##         because the GF is not provided in package lhs)
primes <- primes::primes
## add further primes, up to 10099
primesnew <- rep(NA,1000)
lastprime <- max(primes)
i <- 0
while (lastprime<10099){
  i <- i+1
  lastprime <- primes::next_prime(lastprime)
  primesnew[i] <- lastprime
}

primes <- c(primes, primesnew[1:240])
length(primes)
## maximum power for primes in the vector
maxpower <- c(13, 8, 5, 4, rep(3,4), rep(2,16), rep(1,976+240))

primeslong <- unlist(mapply(rep,primes, maxpower))
power <- unlist(mapply(":", rep(1, length(maxpower)), maxpower))
qs <- c(sort(primeslong^power))
length(qs)

primedat_old <- primedat

primedat <- data.frame(q=qs, primitive=NA)
any(!primedat_old$q %in% primedat$q)
## avoid new calculations, both are sorted
primedat$primitive[which(primedat$q %in% primedat_old$q)] <-
  primedat_old$primitive

## add primes needed for cyclotomy constructions
## qs <- c(sort(primeslong^power), 8761, 8969, 9049, 9337, 9721, 9817, 9833, 10007, 10009)
## first did the ones without those in qs_add
# qs_add <- c(8761, 8969, 9049, 9337, 9721, 9817, 9833)

## obtain the first primitive whose exponents span the entire group
## in order to avoid having to obtain them at run time of the algorithm
## at first creation, this was done with firstprimitive
## now only the missing ones are filled directly in the data frame
# firstprimitive <- rep(NA, length(qs))
# firstprimitive[1] <- 1

## lhs does not provide galois fields for 53^2 or larger powers
for (i in 1:nrow(primedat)){
  ## omit the prime powers that are not yet implemented
  ## powers of primes > 50
  toolargesquares <- c(53,59,61,67,71,73,79,83,89,97,101)^2
  if (!is.na(primedat$primitive[i] ||
             qs[i] %in% toolargesquares)) next
  print(i)
  q <- qs[i]
  gf <- lhs::create_galois_field(q)
  vec <- rep(0,q-1)
  for (p in 1:(q-1)){
    vec[1] <- p
    for (j in 2:(q-1))
      vec[j] <- CAs:::gf_prod(vec[j-1],p,gf)
    if (max(table(vec))==1){
      primedat$primitive[i] <- p
      break
    }
  }
}

save(primedat, file="c:/rtests/CAsbak/primedat.RData")

save(KSKnk, primedat, file="R/sysdata.rda", compress="xz")
