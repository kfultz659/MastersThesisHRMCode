####################################################################################
#
# 10 fold cross validation approach to the HRM project
#
####################################################################################

# Clear everything from R to ensure we start clean.
rm( list = ls() )

# Set the working directory
#setwd('G:/My Drive/Research/HRM Project/CVAnalysis/')
setwd("~/CJS/HRM/Validation Studies/Integrated Quantifiler Trio Assay/Consensus Training Set Study/codetofindthebestknots___")

# Read in the functions that help process the analysis
source( "CVSSFn1.R")

# Read in the data.
TotData1 <- read.csv( file.choose(), header = TRUE, stringsAsFactors = FALSE )

# Set the Locus
Locus1 <- "D18"


set.seed(10)
ID1 <- unique( TotData1$Sample )
Ind1full <- rep( 1:10, 30 )[1:length(ID1)]                        ####### Change so all the samples can be used.##
Ind1Scr <- sample( Ind1full, length(ID1), replace = FALSE )
SS10Split <- data.frame( Loc = rep( Locus1, length(ID1)),
                         ID = ID1,
                         Group = Ind1Scr)


# Read in the Randomization file
#SS10Split <- read.csv( "SS10FoldSplit.csv", header = TRUE )

# Set the Degree
Degree1 <- 2

# Initial Number of Knots
nKnot1 <- 100

# Set the number of searches 
nStep1 <- 100

# Set up the intervals for each of D5 and D18
if( Locus1 == "D5"){
  lower1val <- 60.000
  upper1val <- 73.999
}else{
  lower1val <- 74.000
  upper1val <- 95.000
}


TotData1$ID2 <- TotData1$Sample

# Grab the loci needed
SS10SplitDn <- SS10Split[ SS10Split$Loc == Locus1, ]
DnData <- TotData1[ (TotData1$ID2 %in% SS10SplitDn$ID) & TotData1$X <= upper1val & TotData1$X >= lower1val, ]

# Do LDA search
LDACVSearch1( nStep1, nKnot1, lower1val,
              upper1val, DnData, SS10SplitDn,
              Degree1 )

SVMRadialCVSearch1( nStep1, nKnot1, lower1val,
                    upper1val, DnData, SS10SplitDn,
                    Degree1 )
 
SVMLinearCVSearch1( nStep1, nKnot1, lower1val,
                    upper1val, DnData, SS10SplitDn,
                    Degree1 )

CARTCVSearch1( nStep1, nKnot1, lower1val,
               upper1val, DnData, SS10SplitDn,
               Degree1 )

# Add a starting knot to the model




