## code for reading the 2-level files available
## from ChristopherSmolen's repository

## code for reading the files
## and storing them in TJ2level_CAs

## Author: Ulrike Groemping

############### prepare the list of arrays ########################################
## pfad_extdata assigned outside of this file (a local path)
fileloc <- paste(pfad_extdata, "Smolen/2level", sep="/")
toberead <- list.files(fileloc)
SMOLENcat <- data.frame(t=rep(6,4), k=16:19, v=rep(2,4), N=c(179, 222, 255, 285))
SMOLENcat <- cbind(SMOLENcat, nameInSMOLEN2level_CAs=paste0("ca", SMOLENcat$N,".",
                   SMOLENcat$t,".",SMOLENcat$k,".", SMOLENcat$v))
rownames(SMOLENcat) <- toberead
fns <- rownames(SMOLENcat)[which(SMOLENcat[,"v"]==2 & !SMOLENcat$nameInSMOLEN2level_CAs=="")]
length(setdiff(toberead, fns))  ## should be 0
length(setdiff(fns, toberead))  ## should be 0

SMOLEN2level_CAs <- vector(mode="list", length=length(fns))
m <- 0
for (i in 1:length(fns)){
    m <- m+1
    print(fns[i])
    SMOLEN2level_CAs[[m]] <- readCA(paste0(fileloc,"/", fns[i]),
                                    flexible.symbols = 2,
                                    ninstruct = 0,
                                origin="ChristopherSmolen")
    ## source and origin need to be adapted
}
names(SMOLEN2level_CAs) <- SMOLENcat[fns,]$nameInSMOLEN2level_CAs


# save(SMOLEN2level_CAs, file="C:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
########################################################################################

## check that function smolenCA works as expected
smolenCA(6,18,2)  ## stored array

save(SMOLENcat, file="c:/rtests/CAs/data/SMOLENcat.rda", compress="xz")
save(SMOLEN2level_CAs, file="c:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
