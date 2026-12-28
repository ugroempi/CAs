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
## SMOLENcat_add available from external read

SMOLENcat_add$nameInSMOLEN_CAs <- paste0("ca", SMOLENcat_add$N, ".",
                   SMOLENcat_add$t,".",SMOLENcat_add$k,".", SMOLENcat_add$v)
rownames(SMOLENcat_add) <- toberead
fns <- rownames(SMOLENcat_add)[which(SMOLENcat_add[,"v"]%in% 3:4 &
                                       !SMOLENcat_add$nameInSMOLEN_CAs=="")]
length(setdiff(toberead, fns))  ## should be 0
length(setdiff(fns, toberead))  ## should be 0

SMOLEN_CAs_add <- vector(mode="list", length=length(fns))
m <- 0
for (i in 1:length(fns)){
    m <- m+1
    print(fns[i])
    SMOLEN_CAs_add[[m]] <- readCA(paste0(fileloc, fns[i]),
                                    #flexible.symbols = 2,
                                    ninstruct = 0,
                                origin="SmolenRepo")
    ## source and origin need to be adapted
}
names(SMOLEN_CAs_add) <- SMOLENcat_add[fns,]$nameInSMOLEN_CAs

SMOLEN_CAs <- c(SMOLEN2level_CAs, SMOLEN_CAs_add)

names(SMOLENcat) <- c("t","k","v","N","nameInSMOLEN_CAs")
SMOLENcat <- rbind(SMOLENcat, SMOLENcat_add[,c(1:4,8)])
# save(SMOLENcat, file="C:/rtests/CAs/data/SMOLENcat.rda", compress="xz")
# save(SMOLEN_CAs, file="C:/rtests/CAs/data/SMOLEN_CAs.rda", compress="xz")

# save(SMOLEN2level_CAs, file="C:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
########################################################################################

## check that function smolenCA works as expected
smolenCA(6,18,2)  ## stored array

save(SMOLENcat, file="c:/rtests/CAs/data/SMOLENcat.rda", compress="xz")
save(SMOLEN2level_CAs, file="c:/rtests/CAs/data/SMOLEN2level_CAs.rda", compress="xz")
