#!/usr/bin/env Rscript

# Script for determination of HRD score

library(getopt)

################################################################################
## Annotate segments with DUP/DEL/LOH/TCNneutral/NA based on full ploidy and CN 
## segment 
################################################################################



spec <- matrix(c( 'merged_segments_file',       's', 1, "character",
                  'ploidy',                     'p', 1, "integer",
                  'patientsex',                 'g', 1, "character",
                  'cutoff',                     't', 1, "numeric",
                  'pid',                        'i', 1, "character",
                  'outfile',                    'o', 1,  "character",
                  'outDetailFile',              'd', 1,  "character",
                  'cytobandsFile',              'c', 1,  "character",
                  'centromereFileForHRD',       'e', 1,  "character",
                  'centromereFileForTAI',       'f', 1,  "character"
), ncol = 4, byrow = TRUE)
opt = getopt(spec);
for(item in names(opt)){
  assign( item, opt[[item]])
}

# define subtelomericCytobands which contains telomeric regions as they are defined in TelomereHunter.
cytoband.df <- read.table(cytobandsFile, header=F, stringsAsFactor=FALSE)
colnames(cytoband.df) = c("chrom","start", "end","cytoband","giemsa")
cytoband.df$chrom = gsub("chr", "", cytoband.df$chrom)
cytoband.df$chrom = as.character(cytoband.df$chrom)
cytoband.df = cytoband.df[order(cytoband.df$chrom, cytoband.df$start),]
cytobandPerChr <- split(cytoband.df, cytoband.df$chrom)
subtelomericCytobands = lapply(cytobandPerChr, function(currentBands) {
  return(rbind(currentBands[1,],currentBands[nrow(currentBands),]))
})


centromers <- read.table(centromereFileForTAI, header=FALSE, sep="\t", stringsAsFactor=FALSE)
colnames(centromers) <- c("chromosome", "start","end", "arm", "cytoband")

newCentromers <- read.csv(centromereFileForHRD, header=T, sep="\t", stringsAsFactor=FALSE, comment.char = "", check.names = F)
newCentromers$chrom = gsub("chr", "", newCentromers$chrom)
newCentromers = newCentromers[newCentromers$type == "centromere",]
rownames(newCentromers) = newCentromers$chrom
newCentromers = newCentromers[,c("chromStart","chromEnd")]
colnames(newCentromers) = c("start","end")



merged.df <- read.table(merged_segments_file, header=TRUE, sep="\t", stringsAsFactors = F)

#- HRD score: 15MB
merged.df$roundTCN <- round(merged.df$tcnMean)


tcnStatePerChrom = sapply(unique(merged.df$chromosome), function(chr) {
#  return (nrow(unique(merged.df[merged.df$chromosome==chr,c("type", "roundTCN")])))
  return (nrow(unique(merged.df[merged.df$chromosome==chr,c("CNA.type", "roundTCN")])))
})
names(tcnStatePerChrom) = unique(merged.df$chromosome)
selNoChangeChr <- names(tcnStatePerChrom)[which(tcnStatePerChrom==1)]
selNoChangeChr = selNoChangeChr[selNoChangeChr!="X"]

if( length(selNoChangeChr) != length(which(! unique(merged.df$chromosome) %in% "X")) ){
  merged.df <- merged.df[! merged.df$chromosome %in% selNoChangeChr,]
  index.merged.df.withoutChrX = which(merged.df$chromosome != "X" )
  merged.df.HRD = merged.df[index.merged.df.withoutChrX,]
  
  segmentsPerChr <- split(merged.df.HRD, merged.df.HRD$chromosome)
  
  cat("\nLoop over chromosomes to potentially merge segments on both sides of centromere.\n")
  mergedReduced.df.List = lapply( names(segmentsPerChr), function(currentChrom) {
    # currentChrom="1"
    print(currentChrom)
    currentSegments.merged.df = segmentsPerChr[[currentChrom]]
    currentCentromereRegion = newCentromers[currentChrom,]
    
    currentSegments.merged.df$distance_SegmentEndToCentromereStart = currentCentromereRegion$start - currentSegments.merged.df$end # p arm
    currentSegments.merged.df$distance_SegmentStartToCentromereEnd = currentSegments.merged.df$start - currentCentromereRegion$end # q arm
    
    index.pArmSegments = which( currentSegments.merged.df$distance_SegmentEndToCentromereStart > 0)
    if (length(index.pArmSegments) > 0) {
      indexIndex.pArm = which.min(currentSegments.merged.df[index.pArmSegments,"distance_SegmentEndToCentromereStart"])
      centromerAdjacentSegment.pArm = currentSegments.merged.df[index.pArmSegments[indexIndex.pArm], ]
    } else {
      centromerAdjacentSegment.pArm = NA
    }
    
    index.qArmSegments = which( currentSegments.merged.df$distance_SegmentStartToCentromereEnd > 0)
    if (length(index.qArmSegments) > 0) {
      indexIndex.qArm = which.min(currentSegments.merged.df$distance_SegmentStartToCentromereEnd[index.qArmSegments])
      centromerAdjacentSegment.qArm = currentSegments.merged.df[index.qArmSegments[indexIndex.qArm], ]
    } else {
      centromerAdjacentSegment.qArm = NA
    }
    
    if (!all(is.na(centromerAdjacentSegment.pArm)) & !all(is.na(centromerAdjacentSegment.qArm))) {
      if ( all(!is.na(centromerAdjacentSegment.pArm[,c("A","B")])) &
           all(!is.na(centromerAdjacentSegment.qArm[,c("A","B")])) &
           centromerAdjacentSegment.pArm$A == centromerAdjacentSegment.qArm$A &
           centromerAdjacentSegment.pArm$B == centromerAdjacentSegment.qArm$B ) {
        # w.l.o.g. take the p arm segment and extend it up to the end of the q arm segment
        # then, delete the q arm segment
        # for HRD determination, where LOH events are counted, it is ensured that both p and q arm segments
        # will have the same type, as allele specific copy numbers are equal.
        currentSegments.merged.df[index.pArmSegments[indexIndex.pArm], "end"] = centromerAdjacentSegment.qArm$end
        currentSegments.merged.df = currentSegments.merged.df[-index.qArmSegments[indexIndex.qArm],]
        cat(paste0("\tmerged segments in Chr",currentChrom,"\n"))
      }
    }
    
    return(currentSegments.merged.df)
  })
  mergedReduced.df = do.call(rbind, mergedReduced.df.List)
  
  index.HRDSmooth = which(grepl("LOH", merged.df.HRD$CNA.type) & merged.df.HRD$length>15000000 )
  index.HRDSmoothReduced = which(grepl("LOH", mergedReduced.df$CNA.type) & mergedReduced.df$length>15000000 )
  numberHRDSmooth  <- length( index.HRDSmooth )
  numberHRDSmoothReduced  <- length( index.HRDSmoothReduced )
  write.table( merged.df.HRD[index.HRDSmooth,], outDetailFile, sep="\t", row.names=FALSE, quote=FALSE )
  write.table( mergedReduced.df[index.HRDSmoothReduced,], paste0(outDetailFile,".CentromerReduced.txt"), sep="\t", row.names=FALSE, quote=FALSE )
  
  # HRDLoss is depcreacted [20180920]
  numberHRDLoss    <- length( which(grepl("(LOH)|(DEL)", merged.df.HRD$CNA.type) & merged.df.HRD$length>15000000 ) )
  numberHRDLossReduced    <- length( which(grepl("(LOH)|(DEL)", mergedReduced.df$CNA.type) & mergedReduced.df$length>15000000 ) )
  
  
  
  
  TAI=0
  TAI <- sum( sapply( segmentsPerChr, function(segs){
    # segs = segmentsPerChr[["9"]]
    TAI_chr = 0
    segs$A = as.character(segs$A)
    segs$B = as.character(segs$B)
    # minimum length of TAI candidate regions: 11 Mbp
    # (according to Suppl. Doc1; Timms et al., Myriad Genetics Inc., Association of BRCA1/2 Defects with Genomic Scores Predictive of DNA Damage Repair Deficiency Among Breast Cancer Subtypes
    currentChrom = segs$chromosome[1]
    endOfpArmSubtelomericRegion = subtelomericCytobands[[currentChrom]][1,"end"]
    startOfqArmSubtelomericRegion = subtelomericCytobands[[currentChrom]][2,"start"]
    if( # segment starts in telomeric region
      segs[1,"start"] < endOfpArmSubtelomericRegion &
      # segment does not cross centromere
      segs[1,"end"] <= mean(c(newCentromers[currentChrom,"start"], newCentromers[currentChrom,"end"])) &
      segs[1,"length"] >= 11000000 &
      # imbalanced ?
      !is.na(segs[1,"A"]) & !is.na(segs[1,"B"]) &
      segs[1,"A"] != segs[1,"B"] ) {
      TAI_chr <- TAI_chr + 1
    }
    if( # segment starts after centromeric region
      segs[nrow(segs),"start"] >= mean(c(newCentromers[currentChrom, "start"], newCentromers[currentChrom, "end"])) &
      # segment ends within subtelomeric region
      segs[nrow(segs),"end"] > startOfqArmSubtelomericRegion &
      segs$length[nrow(segs)] >= 11000000 &
      # imbalanced ?
      !is.na(segs[nrow(segs),"A"]) & !is.na(segs[nrow(segs),"B"]) &
      segs[nrow(segs),"A"] != segs[nrow(segs),"B"] ) {
      TAI_chr <- TAI_chr + 1
    }
    return(TAI_chr)
  }) )

  # LST score
  i=1
  LST=0
  if (nrow(merged.df) > 1) {
    for( j in 2:nrow(merged.df) ){
      if( merged.df$chromosome[i] != merged.df$chromosome[j] | merged.df$length[i] < 10e6 | merged.df$length[j] <10e6 ){
        i=i+1
        next
      }
      if( merged.df$start[j] - merged.df$end[i] > 1){
        i=i+1
        next
      }
      if( abs(merged.df$tcnMean[j] - merged.df$tcnMean[i]) > cutoff){
        LST=LST+1
      }
      i=i+1
    }
  }

  # LSTReduced score
  i=1
  LSTReduced=0
  if (nrow(mergedReduced.df) > 1) {
    for( j in 2:nrow(mergedReduced.df) ){
      if( mergedReduced.df$chromosome[i] != mergedReduced.df$chromosome[j] | mergedReduced.df$length[i] < 10e6 | mergedReduced.df$length[j] <10e6 ){
        i=i+1
        next
      }
      if( mergedReduced.df$start[j] - mergedReduced.df$end[i] > 1){
        i=i+1
        next
      }
      if( abs(mergedReduced.df$tcnMean[j] - mergedReduced.df$tcnMean[i]) > cutoff){
        LSTReduced=LSTReduced+1
      }
      i=i+1
    }
  }
}else{
  # all chromosomes have only 1 state
  numberHRDSmooth <- 0
  numberHRDLoss <- 0
  numberHRDSmoothReduced <- 0
  numberHRDLossReduced <- 0
  LST <- 0
  LSTReduced <- 0
  TAI = 0
}

out.data <- data.frame( pid, numberHRDSmooth, numberHRDSmoothReduced, TAI, LST, LSTReduced, numberHRDLoss, numberHRDLossReduced)
colnames(out.data) = c("PID", "numberHRDSmooth", "numberHRDSmoothCentromereReduced", "TAI", "LST", "LSTCentromereReduced", "numberHRDLoss", "numberHRDLossCentromereReduced")
write.table( out.data, outfile, sep="\t", row.names=FALSE, quote=FALSE )


