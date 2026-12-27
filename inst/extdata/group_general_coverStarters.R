## General starter ingredients for Groupshift.R

groupshiftStarters <- list(
  '3'=list(  ## strength t
    '2'=list( ## v, so far all by Smolen and with blocks
       '56'=c(0,0,1,0,1,0,0,0,1,0,0,1,1,0,0,1,1,1,1,1,1,0,1,0,0,1,0,1,0,1,1,1,1,1,0,0,1,0,0,0,1,1,1,0,0,0,1,0,0,0,1,0,1,1,0,1),
       '58'=c(0,0,1,0,1,1,0,1,1,1,0,1,0,0,0,1,1,1,0,0,1,1,1,0,1,0,0,0,1,1,0,0,0,0,0,1,0,0,1,1,1,1,0,1,0,0,1,0,1,1,1,0,0,1,0,0,1,1)
    ),
    '3'=list(  ## v
       '14'=c(0, 1, 1, 2, 0, 2, 0, 0, 2, 2, 1, 0, 1, 0), ## RuffledZest
       '16'=c(0,1,2,1,1,0,1,1,1,0,2,0,0,1,0,0), ## RuffledZest
       '18'=rbind(c(2,0,1,0,1,0,2,2,0,1,2,2,1,2,1,0,0,0),
                  c(2,2,0,1,1,0,0,1,1,0,2,1,1,0,2,1,2,0),
                  c(0,1,0,0,2,2,2,2,1,0,2,0,1,0,0,2,0,2),
                  c(1,0,2,1,1,1,2,2,2,1,1,1,1,0,0,1,1,2),
                  c(0,1,2,2,0,2,0,1,2,1,1,2,1,0,2,0,0,0),
                  c(1,0,0,0,0,1,0,2,0,1,0,0,0,0,2,2,2,0),
                  c(2,2,2,0,2,2,2,2,2,2,0,1,0,1,2,1,0,0),
                  c(0,0,0,1,0,1,2,1,0,2,2,1,2,1,2,0,0,2),
                  c(1,1,0,1,1,0,2,1,2,2,0,2,0,0,1,2,0,1),
                  c(0,0,2,1,1,2,0,2,2,0,2,0,0,1,1,0,2,1),
                  c(1,2,2,1,2,1,1,0,0,0,2,2,0,0,0,0,0,0),
                  c(2,2,2,1,1,2,0,1,0,1,0,0,2,2,0,2,0,2),
                  c(0,1,1,1,2,0,2,1,0,1,1,0,0,1,0,1,2,0),
                  c(0,2,0,2,1,1,2,0,2,2,0,0,1,2,0,0,2,0),
                  c(0,2,0,0,1,1,0,0,1,1,1,2,0,1,1,1,0,2),
                  c(0,2,1,1,0,2,1,2,0,2,0,2,1,0,1,1,2,2),
                  c(1,2,0,1,2,2,2,2,1,1,1,2,2,2,2,0,2,1),
                  c(0,2,1,2,1,2,2,0,0,1,2,1,0,0,2,2,1,1)),
       '21'=c(0,1,2,1,0,2,2,1,2,1,1,2,2,2,2,0,1,1,1,0),  ## ruffledzest
       '22'=c(0,1,1,2,0,1,0,2,1,1,0,1,2,2,1,0,1,0,0,0,0,0)  ## RuffledZest
                    ),
    '8'=list( ## v
      '16'=c(3,6,2,4,1,1,5,7,0,7,4,5,3,2,0,6)
    )
           ),
   '4'=list(
     '3'=list(
       '11'=list(c(1,2,2,2,1,0,1,0,0,0,0),
                 c(2,2,2,1,2,1,1,2,1,1,1),
                 c(1,0,1,1,0,1,1,1,0,0,0),
                 c(1,1,1,1,1,1,1,1,1,1,1)),
       '12'=c(2,2,1,2,1,2,1,1,0,0,0,0),
       '29'=list(c(0,0,0,0,1,0,1,2,1,2,0,1,1,2,2,2,1,1,1,0,1,1,2,1,0,2,2,2,2),
                 c(0,0,1,0,0,2,1,2,2,1,0,0,2,1,1,2,1,2,0,1,1,0,1,2,0,2,0,2,2))
              )
           )
  )

groupshiftSpecials <- list(
  '3'=list(  ## strength t
    '2'=list( ## v, so far all by Smolen and with blocks
      '56'=list(moves=c(1,23), consts=list(1,1), use_t_after_circular=c(FALSE, TRUE)),
      '58'=list(moves=c(1,1), consts=list(0,1), use_t_after_circular=c(FALSE, FALSE))
    ),
    '8'=list(
      '16'=list(consts=list(0:7), gftype="2006")
    )
  ),
  '4'=list(  ## strength t
    '3'=list( ## v
       '11'=list(moves=rep(1,4), consts=list(1:2), use_t_after_circular=rep(FALSE, 4)),
       '29'=list(moves=rep(1,4), consts=list(0:2), use_t_after_circular=rep(FALSE, 4))
    )
  )
)

groupshiftCombis <- rbind(
  data.frame(
     t=3,v=3,k=18,groupcols="none",groupels="Z", starters=18, fixcol=NA, blocks=1, addconst=0, addcol=FALSE, Source="raso-2026-12-ca54-t3-k18-v3"),
  data.frame(
    t=3,v=2,k=56,groupcols="Zb",groupels="none", starters=1, fixcol=NA, blocks=2, addconst=1, addcol=FALSE, Source="smolen-2026-11-debate13"),
  data.frame(
    t=3,v=2,k=58,groupcols="Zb",groupels="none", starters=1, fixcol=NA, blocks=2, addconst=1, addcol=FALSE, Source="smolen-2026-11-debate12"),
  data.frame(
    t=3,v=3,k=14,groupcols="Z",groupels="Z", starters=1, fixcol=NA, blocks=1, addconst=3, addcol=FALSE, Source="RuffledZest_cyclic_starter_A_n14.json"),
  data.frame(
    t=3,v=3,k=16,groupcols="Z",groupels="Z", starters=1, fixcol=NA, blocks=1, addconst=3, addcol=FALSE, Source="RuffledZest_cyclic_starter_A_n16.json"),
  data.frame(
    t=3,v=3,k=21,groupcols="Z",groupels="Z", starters=1, fixcol=NA, blocks=1, addconst=3, addcol=TRUE, Source="ruffledzest-cyclic-t3-v3-2026-10"),
  data.frame(
    t=3,v=3,k=22,groupcols="Z",groupels="Z", starters=1, fixcol=NA, blocks=1, addconst=0, addcol=FALSE, Source="RuffledZest_cyclic_starter_A_n22.json"),
  data.frame(
    t=4,v=3,k=11,groupcols="custom",groupels="fun.4.11.3", fixcol=NA, starters=1, blocks=4, addconst=0, addcol=FALSE, Source="vandergalien-t4-k10-13-v3-2026-12"),
  data.frame(
    t=4,v=3,k=12,groupcols="PSL",groupels="none", starters=1, fixcol=NA, blocks=1, addconst=3, addcol=FALSE, Source="vandergalien-t4-k10-13-v3-2026-12"),
  data.frame(
    t=4,v=3,k=29,groupcols="Z",groupels="AGL2", starters=2, fixcol=NA, blocks=1, addconst=3, addcol=FALSE, Source="Abdullah Baig"),
  data.frame(
    t=3,v=8,k=16,groupcols="Z",groupels="AGL2", starters=1, fixcol=16, blocks=1, addconst=8, addcol=FALSE, Source="Abdullah Baig")
)

## may have to become more sophisticated
groupshiftCombis$N <-
  ((groupshiftCombis$k-groupshiftCombis$addcol - !is.na(groupshiftCombis$fixcol))^(!groupshiftCombis$groupcols=="none")*(groupshiftCombis$starters)/groupshiftCombis$blocks)*ifelse(
    groupshiftCombis$groupels=="none",1,
    ifelse(groupshiftCombis$groupels=="Z",groupshiftCombis$v,
           ifelse(groupshiftCombis$groupels=="AGL2",groupshiftCombis$v*(groupshiftCombis$v-1),NA))) + groupshiftCombis$addconst
## handle the special case with groupcols="PSL"
groupshiftCombis[8,"N"] <- 156
groupshiftCombis[9,"N"] <- 168

## check that it works
for (i in 1:nrow(groupshiftCombis)){
  hilf <- groupshiftCombis[i,]
  D <- groupshiftCA(hilf$t, hilf$k, hilf$v)
  print(i)
  if (!nrow(D)==hilf$N) print("wrong dimension")
  if (!ca_verify(D, hilf$t)$covered) print("wrong t")
}

save(groupshiftCombis, file="c:/rtests/CAs/data/groupshiftCombis.rda", compress="xz")
save(groupshiftStarters, file="c:/rtests/CAs/data/groupshiftStarters.rda", compress="xz")
save(groupshiftSpecials, file="c:/rtests/CAs/data/groupshiftSpecials.rda", compress="xz")
