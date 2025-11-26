#!/usr/bin/env Rscript

library(GenomicRanges)
library(zoo)
library(data.table) # read files faster with fread
options(stringsAsFactors=F)

# parse command-line arguments
args <- commandArgs(T)

if (length(args) != 17)
	stop("Usage: plotter_igv_track.R regions.cnr segments.cns baf.tsv output_prefix plot_width plot_height plot_smoothing ylim tumorCNN controlCNN chromosomeLengthsFile ACEseqOutputFile igvTrackFile outputFile_INFORM outputFile_INFORM_CHR geneAnnotationFile annotatePlotsWithGenes")


regionsCNR <- args[1]
segmentsCNS <- args[2]
bafTSV <- args[3]
outputFile <- args[4]
plotWidth <- as.integer(args[5]) # 2000
plotHeight <- as.integer(args[6]) # 1200
plotSmoothing <- as.integer(args[7]) # 4
ylim <- as.numeric(args[8]) # 3
tumorCNN <- args[9]
controlCNN <- args[10]
chromosomeLengthsFile <- args[11]
ACEseqFile <- args[12]
igvTrackFile <- args[13]
outputFile_INFORM <- args[14]
outputFile_INFORM_CHR <- args[15] # replace CHROM_PLACEHOLDER with paste0(Chr,chr)
geneAnnotationFile <- args[16]
annotatePlotsWithGenes <- args[17]

if (annotatePlotsWithGenes == "true") {
	annotatePlotsWithGenes = T
} else {
	annotatePlotsWithGenes = F
}

# read input files
if (annotatePlotsWithGenes) {
	geneAnnotations = read.table(geneAnnotationFile, sep = "\t", header = T, stringsAsFactors = F)
}

regions <- as.data.frame(fread(regionsCNR, header=T, sep="\t"))
segments <- read.table(segmentsCNS, header=T, sep="\t")
baf <- read.table(bafTSV, header=T, sep="\t")
baf$baf.control = baf$control_alt_freq/baf$controlCov
  # annotate baf values with weight of corresponding exon target region
  regions.GR = makeGRangesFromDataFrame(regions)
  baf.GR = makeGRangesFromDataFrame(baf, start.field = "position", end.field = "position")
  overlaps = findOverlaps(baf.GR, regions.GR)
  baf$weight = NA
  baf[queryHits(overlaps),"weight"] = regions[subjectHits(overlaps),"weight"] 
tumorCNN = as.data.frame(fread(tumorCNN, header=T, sep="\t"))
controlCNN = as.data.frame(fread(controlCNN, header=T, sep="\t"))
chromosomeLengths = read.table(chromosomeLengthsFile, header=F, sep="\t") 
colnames(chromosomeLengths) = c("Chromosome", "Length")
chromosomeNames = chromosomeLengths$Chromosome
chromosomeLengths = chromosomeLengths$Length
names(chromosomeLengths) = chromosomeNames

chromosomeOffsets <- cumsum(as.numeric(chromosomeLengths))
chromosomeOffsets <- c(0, chromosomeOffsets[0:(length(chromosomeOffsets)-1)])
names(chromosomeOffsets) <- names(chromosomeLengths)
chromosomeMids <- cumsum(as.numeric(chromosomeLengths))
chromosomeMids <- (chromosomeMids + chromosomeOffsets)/2
names(chromosomeMids) <- names(chromosomeLengths)

# assign regions to segments
regions$regionId <- 1:nrow(regions)
regions$scaledPos <- (regions$start + regions$end)/2 + chromosomeOffsets[regions$chromosome]
segmentStart <- integer(nrow(regions))
segmentLog2 <- integer(nrow(regions))
regionsChromosome <- regions$chromosome
regionsStart <- regions$start
system.time( for (i in 1:nrow(regions)) {
	overlappingSegments <- segments[segments$chromosome == regionsChromosome[i] & segments$start <= regionsStart[i] & segments$end >= regionsStart[i], c("start", "log2")]
	segmentStart[i] <- ifelse(nrow(overlappingSegments) == 0, -1, overlappingSegments$start[1])
	segmentLog2[i] <- ifelse(nrow(overlappingSegments) == 0, -1, overlappingSegments$log2[1])
	# Question: why set -1 as NA alternative? log2 could be -1 for example! better: -99?
} )

regions$segmentStart <- segmentStart
regions$segmentLog2 <- segmentLog2

# for each segment, find first and last region in the segment
firstRegionInSegment <- rep(1, nrow(regions))
regionsInSameSegment <- regions[2:nrow(regions), "segmentStart"] == regions[1:(nrow(regions)-1), "segmentStart"]
for (i in 2:nrow(regions))
	firstRegionInSegment[i] <- ifelse(regionsInSameSegment[i-1], firstRegionInSegment[i-1], i)
regions$firstRegionInSegment <- firstRegionInSegment
lastRegionInSegment <- rep(nrow(regions), nrow(regions))
regionsInSameSegment <- regions[1:(nrow(regions)-1), "segmentStart"] == regions[2:nrow(regions), "segmentStart"]
for (i in (nrow(regions)-1):1)
	lastRegionInSegment[i] <- ifelse(regionsInSameSegment[i], lastRegionInSegment[i+1], i)
regions$lastRegionInSegment <- lastRegionInSegment

# smoothen regions within segments for sharper bands in the plot
system.time( regions$smoothLog2 <- apply(regions[, c("firstRegionInSegment", "lastRegionInSegment", "regionId")], 1, function(region) {
	smoothingWindow <- rep(region["regionId"], 2*plotSmoothing+1)
	regionLeft <- region["regionId"]
	regionRight <- region["regionId"]
	for (i in 1:plotSmoothing) {
		regionLeft <- regionLeft - 1
		if (regionLeft < region["firstRegionInSegment"])
			regionLeft <- region["lastRegionInSegment"]
		regionRight <- regionRight + 1
		if (regionRight > region["lastRegionInSegment"])
			regionRight <- region["firstRegionInSegment"]
		smoothingWindow[plotSmoothing+1-i] <- regionLeft
		smoothingWindow[plotSmoothing+1+i] <- regionRight
	}
	return(weighted.mean(regions[smoothingWindow, "log2"], regions[smoothingWindow, "weight"]))
}) )



# prepare CNV plot
regionsOffTheChart <- regions[abs(regions$smoothLog2) > ylim,]
baf.forLevelEstimation = baf[baf$baf.control>0.3 & baf$baf.control<0.7,]
segments$segmentID = rownames(segments)
segments$width = round((segments$end-segments$start)/1e6,2)
baf$bafID = as.integer(rownames(baf))
baf.forLevelEstimation$bafID = as.integer(rownames(baf.forLevelEstimation))
BAFLevels = apply(segments[,c("chromosome","start","end","segmentID")], 1, function(segment) {
  baf.part = baf.forLevelEstimation[
    as.character(baf.forLevelEstimation$chromosome)==as.character(segment["chromosome"]) &
      baf.forLevelEstimation$position>=as.integer(segment["start"]) &
      baf.forLevelEstimation$position<=as.integer(segment["end"]),]
  # only use BAFdata/SNPs which have a weight (because they are within an exon target region)
  baf.part = baf.part[!is.na(baf.part$weight),]
  
  
  # Define tcnNbrOfHets to be the number of heterozygous SNPs
  # That is, which have meet 0.3<=BAF<=0.7
  # heterozygousIndices = which(baf.part$baf>=0.3 & baf.part$baf<=0.7)
  # redundant criterion check...
  heterozygousIndices = which(baf.part$baf.control>=0.3 & baf.part$baf.control<=0.7)
  tcnNbrOfHets = length(heterozygousIndices)
  
  
  # only accept segments which are represented by at least 20 heterozygous SNPs
  if (nrow(baf.part) < 20) {
    return (list(segmentID=as.character(segment["segmentID"]), leftLevel=NA, rightLevel=NA, middleLevel=NA, minBAFId=NA, maxBAFId=NA, nrOfPeaks=NA, tcnNbrOfHets=tcnNbrOfHets, meanCovB=NA, meanCovB2=NA))
    # return (-99)
  }
  
  
  dens = density(baf.part$baf, bw = 0.05)
  # plot(dens); abline(v=0.5, col="red")
  LevelAroundPoint5 = mean(dens$y[dens$x>=0.45 & dens$x<=0.55])
  dens.left = dens$y[dens$x>0.05 & dens$x<0.5]
  dens.right = dens$y[dens$x>0.5  & dens$x<0.95]
  leftPeakBAF = max(dens.left)
  rightPeakBAF = max(dens.right)
  leftLevel = dens$x[which.max(dens.left)+length(which(dens$x<0.05))]
  rightLevel = dens$x[which.max(dens.right) + length(which(dens$x<0.5))]
  if (length(leftLevel)==0 || length(rightLevel)==0) {
    return (list(segmentID=as.character(segment["segmentID"]), leftLevel=NA, rightLevel=NA, middleLevel=NA, minBAFId=NA, maxBAFId=NA, nrOfPeaks=NA, tcnNbrOfHets=NA, meanCovB=NA, meanCovB2=NA))
    # return (-99)
  }
  
  majorAlleleCount = sapply(heterozygousIndices, function(index) {
    count.alt = baf.part[index,"tumor_alt_freq"]
    count.ref = baf.part[index,"tumorCov"] - count.alt
    return( ifelse(count.alt>count.ref,count.alt,count.ref) )
  })
  if (rightLevel-leftLevel < 0.05) {
    # upper and lower BAF cloud are very close to each other --> continue with mean BAF level and check
    # whether it is close to 0.5
    middleLevel = mean(c(leftLevel, rightLevel))
    meanCovB = mean( baf.part[heterozygousIndices,"tumor_alt_freq"] )
    # use meanCovB2 in order to have "correct" meanCovB availabel if segment is set to 2 peaks later in downstream analyses
    meanCovB2 = mean( majorAlleleCount/baf.part[heterozygousIndices,"tumorCov"] ) * segments[segment["segmentID"],"depth"]
    # old formula:
    # meanCovB = weighted.mean(baf.part[heterozygousIndices,"tumor_alt_freq"], baf.part[heterozygousIndices,"weight"])
    if (middleLevel-0.5 < 0.05) {
      # if so, set BAF level to 0.5 manually
      return (list(segmentID=as.character(segment["segmentID"]), leftLevel=NA, rightLevel=NA, middleLevel=0.5, minBAFId=min(as.integer(baf.part$bafID)), maxBAFId=max(as.integer(baf.part$bafID)), nrOfPeaks=1, tcnNbrOfHets=tcnNbrOfHets, meanCovB=meanCovB, meanCovB2=meanCovB2))
    } else {
      # otherwise, take the determined mean BAF level
      return (list(segmentID=as.character(segment["segmentID"]), leftLevel=NA, rightLevel=NA, middleLevel=middleLevel, minBAFId=min(as.integer(baf.part$bafID)), maxBAFId=max(as.integer(baf.part$bafID)), nrOfPeaks=1, tcnNbrOfHets=tcnNbrOfHets, meanCovB=meanCovB, meanCovB2=meanCovB2))
    }
  } else {
    # upper and lower BAF cloud are NOT very close to each other
    # is there a local minimum around BAF of 0.5?
    
    meanCovB = mean( majorAlleleCount/baf.part[heterozygousIndices,"tumorCov"] ) * segments[segment["segmentID"],"depth"]
    meanCovB2 = meanCovB
    # old formula:
    # meanCovB = weighted.mean(majorAlleleCount, baf.part[heterozygousIndices,"weight"])
    
    if (LevelAroundPoint5<leftPeakBAF*0.9 & LevelAroundPoint5<rightPeakBAF*0.9) {
      # plot(density(majorAlleleCount), xlim=c(0,100))
      # abline(v=mean(majorAlleleCount))
      # abline(v=segment$depth, col="green")
      return (list(segmentID=as.character(segment["segmentID"]), leftLevel=leftLevel, rightLevel=rightLevel, middleLevel=NA, minBAFId=min(as.integer(baf.part$bafID)), maxBAFId=max(as.integer(baf.part$bafID)), nrOfPeaks=2, tcnNbrOfHets=tcnNbrOfHets, meanCovB=meanCovB, meanCovB2=meanCovB2))
    } else {
      # BAF level of 0.5 has no local minimum --> no two BAF peaks surrounding 0.5 --> only 1 peak with left/right shift
      # --> heterozygous SNPs prefer one allel over the other allel (why?)
      # something wrong here...?
      # indicate weird nature of BAF peak by return -1 as number of BafPeaks
      if (leftPeakBAF > rightPeakBAF) {
        # BAF peak is on the left side
        return (list(segmentID=as.character(segment["segmentID"]), leftLevel=leftLevel, rightLevel=NA, middleLevel=NA, minBAFId=min(as.integer(baf.part$bafID)), maxBAFId=max(as.integer(baf.part$bafID)), nrOfPeaks=-1, tcnNbrOfHets=tcnNbrOfHets, meanCovB=meanCovB, meanCovB2=meanCovB2))
      } else {
        return (list(segmentID=as.character(segment["segmentID"]), leftLevel=NA, rightLevel=rightLevel, middleLevel=NA, minBAFId=min(as.integer(baf.part$bafID)), maxBAFId=max(as.integer(baf.part$bafID)), nrOfPeaks=-1, tcnNbrOfHets=tcnNbrOfHets, meanCovB=meanCovB, meanCovB2=meanCovB2))
      }
    }
  }
})
BAFLevels = as.data.frame(do.call("rbind", BAFLevels))
segments$nrOfPeaks = unlist(BAFLevels$nrOfPeaks)
segments$tcnMean = 2^segments$log2
segments$tcnNbrOfHets = unlist(BAFLevels$tcnNbrOfHets)
segments$meanCovB = unlist(BAFLevels$meanCovB)
segments$meanCovB2 = unlist(BAFLevels$meanCovB2)
# # remove segments for which no heterozygous SNPs were found:
# BAFLevels = BAFLevels[!is.na(BAFLevels$minBAFId) & !is.na(BAFLevels$maxBAFId) & !is.na(BAFLevels$tcnNbrOfHets),]

baf$scaledPos <- baf$position + chromosomeOffsets[baf$chromosome]

# coverage plot from BAF file
coverages.tumor = log2(tumorCNN$depth)
coverages.control = log2(controlCNN$depth)

WindowSize = 51; start = floor((WindowSize-1)/2)+1
coverages.tumor.log2.smoothened = coverages.tumor
coverages.control.log2.smoothened = coverages.control
coverages.tumor.log2.smoothened[(floor((WindowSize-1)/2)+1) : (length(coverages.tumor) - floor((WindowSize-1)/2))] = rollapply(coverages.tumor, width=WindowSize, mean, by.column = FALSE, align = "center" )
coverages.control.log2.smoothened[(floor((WindowSize-1)/2)+1) : (length(coverages.control) - floor((WindowSize-1)/2))] = rollapply(coverages.control, width=WindowSize, mean, by.column = FALSE, align = "center" )
tumorCNN$smoothedLog2Coverage = coverages.tumor.log2.smoothened
controlCNN$smoothedLog2Coverage = coverages.control.log2.smoothened


# assign coverage regions of coverages table to target regions entries
regions_with_depths = merge(regions, tumorCNN[,c(1:3,7)], by=c("chromosome","start","end"), all.x = T)
colnames(regions_with_depths)[length(colnames(regions_with_depths))] = "smoothedLog2Coverage.tumor"
regions_with_depths = merge(regions_with_depths, controlCNN[,c(1:3,7)], by=c("chromosome","start","end"), all.x = T)
colnames(regions_with_depths)[length(colnames(regions_with_depths))] = "smoothedLog2Coverage.control"

regions_with_depths$scaledPos <- (regions_with_depths$start + regions_with_depths$end)/2 + chromosomeOffsets[regions_with_depths$chromosome]

chromosomes <- setNames(1:length(unique(regions$chromosome)), unique(regions$chromosome))
outputFiles = c(outputFile, outputFile_INFORM)
segmentLines = c(T,F)

#print per chrom
for (chr in as.character(unique(segments$chromosome))) {
  # chr="16"

	if (annotatePlotsWithGenes) {
		genesSubset = geneAnnotations[geneAnnotations$chr==chr,]
		genesSubset = genesSubset[order(genesSubset$start),]

		if (nrow(genesSubset)>0) {
			genesSubset$yOffset = 0
			# determine yPos offset
			if (nrow(genesSubset)>1) {
				genesSubset$distance = c(NA,sapply(2:nrow(genesSubset), function(j) {
					genesSubset[(j),"start"] - genesSubset[(j-1),"start"]
				}))
				genesSubset$yHasOffset = genesSubset$distance < 13e6
				genesSubset$yHasOffset[is.na(genesSubset$yHasOffset)] = F
				for (j in 2:nrow(genesSubset)) {
					if (genesSubset[j,"yHasOffset"]) {
						genesSubset[j,"yOffset"] = genesSubset[j-1,"yOffset"]+1
					}
				}
			}

			genesSubset$position = (genesSubset$start+(genesSubset$end - genesSubset$start)/2) #/10/chromosomeLengths[as.character(chr)]
		}
	}


  outfile.chr = gsub("CHROM_PLACEHOLDER", paste0("Chr",chr), outputFile_INFORM_CHR)
  png(outfile.chr, width=plotWidth, height=plotHeight, units="px")
		par(mar=c(0, 5, 4, 0)) # no spacing between CNV anf BAF plots
		par(mfrow=c(4, 1)) # CNV and BAF plots above each other
		regions.chr = regions[regions$chromosome==chr,]
		regions.chr$pos <- (regions.chr$start + regions.chr$end)/2
		plot(
			regions.chr$pos,
			regions.chr$smoothLog2,
			pch=19,
			cex=0.4,
			col="red",
			ylim=c(-ylim, ylim),
			xaxt="n",
			ylab="log2(coverage ratio)",
			xlab="",
			cex.axis=1.5,
			cex.lab=1.5,
			main=paste0("Chr ",chr),
			cex.main=4
		)
		abline(h=0)
		atx=c(seq(from=0, to=max(regions.chr$end), by=10*1e6), round(max(regions.chr$end)/1e6, digits = 0)*1e6)
		atxf = format(atx/1e6, scientific=FALSE)
		axis(1, at=atx, labels=atxf, hadj=0.9, cex.axis=1.3, las=1)

		regionsOffTheChart.chr = regionsOffTheChart[regionsOffTheChart$chromosome==chr,]
		points(
			regionsOffTheChart.chr$regionId,
			sign(regionsOffTheChart.chr$smoothLog2) * ylim,
			pch=ifelse(regionsOffTheChart.chr$smoothLog2 < 0, 6, 2),
			col="red"
		)

		# gene label annotation
		if (annotatePlotsWithGenes) {
			if (nrow(genesSubset)>0) {
				abline(v = genesSubset$position, col = "grey50",lty=5, lwd =0.2)
				text(x = genesSubset$position, y = 3-0.25*genesSubset$yOffset, labels = genesSubset$gene, cex=1.6)
			}
		}

		# make BAF plot
		baf.chr = baf[as.character(baf$chromosome)==chr,]
        if (nrow(baf.chr)==0) {
            plot(-1:1, -1:1, type = "n", axes=FALSE,ann=FALSE)
            text(0,0,"No BAF values")
        } else {
            plot(
                baf.chr$position,
                baf.chr$baf,
                cex=0.2,
                pch=19,
                col="red",
                ylim=c(-0.2, 1.2),
                xaxt="n",
                ylab="BAF",
                xlab="",
                cex.axis=1.5,
                cex.lab=1.5
            )
            axis(1, at=atx, labels=atxf, hadj=0.9, cex.axis=1.3, las=1)
            abline(h=0.5)
            if (annotatePlotsWithGenes) {
                if (nrow(genesSubset)>0) {
                    abline(v = genesSubset$position, col = "grey50",lty=5, lwd =0.2)
                }
            }
        }

  dev.off()
}


# make whole genome plots
for (i  in seq(2)) {
  outputFile = outputFiles[i]
  drawSegmentLines = segmentLines[i]
  png(outputFile, width=plotWidth, height=plotHeight, units="px")
      par(mar=c(0, 5, 0, 0)) # no spacing between CNV anf BAF plots
      par(mfrow=c(4, 1)) # CNV and BAF plots above each other
      plot(
      	regions$scaledPos,
      	regions$smoothLog2,
      	pch=19,
      	cex=0.4,
      	col=ifelse(chromosomes[regions$chromosome] %% 2 == 0, "red", "black"),
      	ylim=c(-ylim, ylim),
      	xaxt="n",
      	ylab="log2(coverage ratio)",
      	xlab="",
      	cex.axis=1.5,
      	cex.lab=1.5
      )
      
      points(
      	regionsOffTheChart$regionId,
      	sign(regionsOffTheChart$smoothLog2) * ylim,
      	pch=ifelse(regionsOffTheChart$smoothLog2 < 0, 6, 2),
      	col=ifelse(chromosomes[regionsOffTheChart$chromosome] %% 2 == 0, "red", "black")
      )
      lines(c(-nrow(regions), 2*nrow(regions)), c(0, 0), col="blue") # zero-line
      text(chromosomeMids, rep(ylim, length(unique(regions$chromosome))), unique(regions$chromosome), cex=1.5) # chromosome labels
      if (drawSegmentLines) {
        points(regions$scaledPos, regions$segmentLog2, pch=19, cex=0.4, col="green") # segments
      }
      # breaks between adjacent chromosomes
      for (x in c(0, cumsum(as.numeric(chromosomeLengths))))
          lines(c(x, x), c(-100, 100), col="grey", lty=2)
  
      # make BAF plot
      plot(
        baf$scaledPos,
        baf$baf,
        cex=0.2,
        pch=19,
        col=ifelse(chromosomes[baf$chromosome] %% 2 == 0, "red", "black"),
        ylim=c(-0.2, 1.2),
        xaxt="n",
        ylab="BAF",
        xlab="",
        cex.axis=1.5,
        cex.lab=1.5
      )
      for (x in c(0, cumsum(as.numeric(chromosomeLengths))))
          lines(c(x, x), c(-100, 100), col="grey", lty=2)
      
      if (drawSegmentLines) {
        apply(BAFLevels, 1, function(level) {
          # level = as.vector(BAFLevels[1,])
          scaledPos.start = baf[as.integer(baf$bafID)==as.integer(level["minBAFId"]),"scaledPos"]
          scaledPos.end = baf[as.integer(baf$bafID)==as.integer(level["maxBAFId"]),"scaledPos"]
          if (!is.na(level["leftLevel"])) {
            levelValue = as.double(level["leftLevel"])
            lines(c(scaledPos.start,scaledPos.end), c(levelValue,levelValue), col="purple", lwd=8)
          }
          if (!is.na(level["rightLevel"])){
            levelValue = as.double(level["rightLevel"])
            lines(c(scaledPos.start,scaledPos.end), c(levelValue,levelValue), col="purple", lwd=8)
          }
          if (!is.na(level["middleLevel"])) {
            levelValue = as.double(level["middleLevel"])
            lines(c(scaledPos.start,scaledPos.end), c(levelValue,levelValue), col="purple", lwd=8)
          }
        })
      }
      
      text(chromosomeMids, rep(-0.2, length(unique(regions$chromosome))), unique(regions$chromosome), cex=1.5) # chromosome labels
  
      ########################################################
      # coverage plot from BAF file
      plot(
        regions_with_depths$scaledPos,
        regions_with_depths$smoothedLog2Coverage.tumor,
        cex=0.2,
        pch=19,
        col=ifelse(chromosomes[regions_with_depths$chromosome] %% 2 == 0, "red", "black"),
        ylim=c(4, 12),
        xaxt="n",
        ylab="median-corrected tumor coverage",
        xlab="",
        cex.axis=1.5,
        cex.lab=1.5
      )
      for (x in c(0, cumsum(as.numeric(chromosomeLengths))))
        lines(c(x, x), c(-100, 100), col="grey", lty=2)
  
      plot(
        regions_with_depths$scaledPos,
        regions_with_depths$smoothedLog2Coverage.control,
        cex=0.2,
        pch=19,
        col=ifelse(chromosomes[regions_with_depths$chromosome] %% 2 == 0, "red", "black"),
        ylim=c(4, 12),
        # xaxt="n",
        ylab="median-corrected control coverage",
        xlab="",
        cex.axis=1.5,
        cex.lab=1.5
      )
      for (x in c(0, cumsum(as.numeric(chromosomeLengths))))
        lines(c(x, x), c(-100, 100), col="grey", lty=2)
      # DONE: coverage plot from BAF file
      ########################################################
  
  dev.off()
}



# make IGV track
track <- data.frame(
	i=1:nrow(regions),
	chr=regions$chromosome,
	pos=as.integer((regions$start + regions$end) / 2),
	fc=regions$smoothLog2
)
outputFile = outputFiles[1]
writeLines(paste0("#track name=", basename(outputFile), " visibility=full viewLimits=-", ylim, ":", ylim, " maxHeightPixels=200 graphType=points"), igvTrackFile)
write.table(track, igvTrackFile, quote=F, col.names=F, row.names=F, sep="\t", append=T)




#####################################################################
# Generate input file for ACEseq purity/ploidy estimation script
# ACEseq.content = as.data.frame(t(apply(segments, 1, function (segment) {
ACEseq.content = lapply(seq(nrow(segments)), function (index) {
  segment=segments[index,]
  chromosome = segment["chromosome"]
    chromosome = gsub('X', 23, chromosome )
    chromosome = gsub('Y', 24, chromosome )

  start = as.integer(segment["start"])
  end = as.integer(segment["end"])
  length = end - start +1
  tcnMean = 2^as.double(segment["log2"])
  tcnNbrOfHets = segment["tcnNbrOfHets"]

  peaks = segment["nrOfPeaks"]
  # map = ifelse(is.na(peaks),"unmappable","mappable")
  map = "mappable"
  
  meanCovT = as.numeric(segment["depth"]) * 1e4
  meanCovB = segment["meanCovB"]
  meanCovB2 = segment["meanCovB2"]
  
  crest = NA
  dhMax = abs(meanCovB/(meanCovT/1e4) - 0.5)*2
  minStart = start
  minStop = end
  maxStart = start
  maxStop = end
  
  names(dhMax) = "dhMax"
  names(peaks) = "peaks"
  return (data.frame(chromosome, start, end, length, tcnMean, tcnNbrOfHets, meanCovT, meanCovB, meanCovB2, map, peaks, crest, dhMax, minStart, minStop, maxStart, maxStop))
})
ACEseq.content = do.call("rbind", ACEseq.content)
ACEseq.content$chromosome = as.integer(ACEseq.content$chromosome)
# replace -1 peaks with 2
ACEseq.content[which(ACEseq.content$peaks==-1),"peaks"] = 2

save(ACEseq.content, file = ACEseqFile)


