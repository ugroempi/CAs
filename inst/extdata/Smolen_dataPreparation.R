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
m <- 0
for (i in 1:length(fns)){
    m <- m+1
    print(fns[i])
    SMOLEN_CAs[[m]] <- readCA(paste0(fileloc, fns[i]),
                                    flexible.symbols = "NA",
                                    ninstruct = 0,
                                origin="SmolenRepo")
    ## source and origin need to be adapted
}

SMOLENcat$source_detail <- NULL
SMOLENcat$filename <- NULL
names(SMOLENcat)
## prepare PCA products for t=2
## this is slow for larger numbers of levels
SMOLENcat$k1 <- NA
for (i in 1:nrow(SMOLENcat)){
  print(hilf <- SMOLENcat[i,])
  if (hilf$t>2 || is.na(hilf$nconst)) next else
  SMOLENcat$k1[i] <- attr(CA_to_PCA(SMOLEN_CAs[[hilf$nameInSMOLEN_CAs]]), "PCAstatus")$k1
}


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
