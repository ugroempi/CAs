## code for reading the 2-level files available
## from ChristopherSmolen's repository

## code for reading the files
## and storing them in TJ2level_CAs

## Author: Ulrike Groemping

############### prepare the list of arrays ########################################
## pfad_extdata assigned outside of this file (a local path)
# fileloc <- paste(pfad_extdata, "Smolen/2level", sep="/")
# fileloc <- paste(pfad_extdata, "Smolen/strength2_3or4level/", sep="/")
fileloc <- pfadextdata
toberead <- list.files(fileloc)
## SMOLENcat available from external read

SMOLENcat$nameInSMOLEN_CAs <- paste0("ca", SMOLENcat$N, ".",
                   SMOLENcat$t,".",SMOLENcat$k,".", SMOLENcat$v)
fns <- paste0(SMOLENcat$nameInSMOLEN_CAs, ".txt")
rownames(SMOLENcat) <- fns
length(setdiff(toberead, fns))  ## should be 0
length(setdiff(fns, toberead))  ## should be 0

SMOLEN_CAs <- vector(mode="list", length=length(fns))
names(SMOLEN_CAs) <- gsub(".txt", "", fns, fixed=TRUE)

for (m in 1:length(fns)){
    hilf <- SMOLENcat[m,]
    print(fns[m])
    ## CA_to_PCA is resource-hungry for larger v
    ## therefore, handle here
    ## where this is not relevant, make first rows constant
    if (hilf$t>2){
      if (is.na(hilf$nconst))
        SMOLEN_CAs[[m]] <- readCA(paste0(fileloc, fns[m]),
                                          flexible.symbols = "NA",
                                          ninstruct = 0,
                                          origin="SmolenRepo")
      else
        SMOLEN_CAs[[m]] <- maxconstant(readCA(paste0(fileloc, fns[m]),
                                            flexible.symbols = "NA",
                                            ninstruct = 0,
                                            origin="SmolenRepo"))
    }
    else{
      if (is.na(hilf$nconst))
        SMOLEN_CAs[[m]] <- readCA(paste0(fileloc, fns[m]),
                                  flexible.symbols = "NA",
                                  ninstruct = 0,
                                  origin="SmolenRepo")
      else
        SMOLEN_CAs[[m]] <- CA_to_PCA(readCA(paste0(fileloc, fns[m]),
                                    flexible.symbols = "NA",
                                    ninstruct = 0,
                                origin="SmolenRepo"))
    }
    ## source and origin might be adapted,
    ## if a more concise info becomes available
}

## better remove dominated rows
remove <- numeric(0)
removals <- vector(mode="list")
for (i in (1:(nrow(SMOLENcat)-1))){
  ti <- SMOLENcat$t[i]
  ki <- SMOLENcat$k[i]
  ki1 <- SMOLENcat$k1[i]

  vi <- SMOLENcat$v[i]
  Ni <- SMOLENcat$N[i]
  TOP <- nrow(SMOLENcat)
  betteri <- i + which(SMOLENcat[(i+1):TOP,]$t == ti &
                         (SMOLENcat[(i+1):TOP,]$k > ki |
                          SMOLENcat[(i+1):TOP,]$k1 > ki1 |
                          SMOLENcat[(i+1):TOP,]$N < Ni) &
                         SMOLENcat[(i+1):TOP,]$k >= ki &
                         SMOLENcat[(i+1):TOP,]$k1 >= ki1 &
                         SMOLENcat[(i+1):TOP,]$v == vi &
                         SMOLENcat[(i+1):TOP,]$N <= Ni)
  if (length(betteri)>0){
    print(i)
    print(betteri)
    remove <- c(remove,i)
    removals[[length(removals)+1]] <- list(better=SMOLENcat$nameInSMOLEN_CAs[betteri],
                                           removed=SMOLENcat$nameInSMOLEN_CAs[i])
  }
}

### now only best ones left
if (length(remove) > 0)
  SMOLENcat <- SMOLENcat[-remove,]
SMOLEN_CAs <- SMOLEN_CAs[SMOLENcat$nameInSMOLEN_CAs]
dim(SMOLENcat)

SMOLENcat$source_detail <- NULL
SMOLENcat$filename <- NULL
names(SMOLENcat)
## prepare PCA products for t=2
## this is slow for larger numbers of levels
# SMOLENcat$k1 <- NA
# for (i in 1:nrow(SMOLENcat)){
#   print(hilf <- SMOLENcat[i,])
#   if (hilf$t>2 || is.na(hilf$nconst)) next else
#   SMOLENcat$k1[i] <- attr(CA_to_PCA(SMOLEN_CAs[[hilf$nameInSMOLEN_CAs]]), "PCAstatus")$k1
# }

k1s <- sapply(SMOLEN_CAs, function(obj) attr(obj, "PCAstatus")$k1)
k1s <- sapply(k1s, function(obj) ifelse(is.null(obj), NA, obj))
SMOLENcat$k1 <- k1s

save(SMOLENcat, file="C:/rtests/CAs/data/SMOLENcat.rda", compress="xz")
save(SMOLEN_CAs, file="C:/rtests/CAs/data/SMOLEN_CAs.rda", compress="xz")

# save(SMOLEN2level_CAs, file="C:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
########################################################################################

## check that function smolenCA works as expected
smolenCA(6,18,2)  ## stored array

# SMOLENcat$nconst taken from the frame at the repo
# for (i in 1:nrow(SMOLENcat)){
#   hilf <- SMOLENcat[i,]
#   arrhilf <- maxconstant(SMOLEN_CAs[[hilf$nameInSMOLEN_CAs]])
#   consts <- lengths(lapply(1:hilf$N, function(obj) unique(arrhilf[obj,])))==1
#   ## TRUE for constant rows
#   SMOLENcat[i,]$nconst <- sum(consts)
# }

# save(SMOLENcat, file="c:/rtests/CAs/data/SMOLENcat.rda", compress="xz")
# save(SMOLEN2level_CAs, file="c:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
