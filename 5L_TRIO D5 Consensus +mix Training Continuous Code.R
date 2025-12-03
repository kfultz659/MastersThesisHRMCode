########################################################
#   Using Knot1 Knots
#  Melt Curve analysis for D5 QuantTrio Consensus Training Data
#           4 - Lot Code
########################################################
#setwd("/Volumes/GoogleDrive/My Drive/Research/HRM Project/Analysis/")
rm( list = ls() )         # clears everything

#setwd("C:/Users/FRSC_TDClab/Desktop/Dawson-Cruz Lab Files/CJS/Consensus Data/Consensus + Mix")
#setwd( "G:/My Drive/Research/HRM Project/CVAnalysis/")
#setwd( "~/CJS/HRM/Validation Studies/Integrated Quantifiler Trio Assay/Mixture Ratios")

# Set the working location, which folder to find all the data
setwd("~/KAF")

library(splines)

########################################################
# Read in the data and preprocess it
########################################################
Train1Raw <- read.csv(file.choose(), 
                      header = TRUE,
                      stringsAsFactors = FALSE )

Valid1Raw <- read.csv(file.choose(), 
                      header = TRUE,
                      stringsAsFactors = FALSE )
#Valid1Raw <- read.csv("032020 Mixture Ratio Validation Sets/032020 D5 D18 1_10 & 10_1 mix11-20 + HEW SS Only Validation Set with Derivative Values - Sheet1.csv", 
#                      header = TRUE,
#                      stringsAsFactors = FALSE )

D5D18Flag <- "D5"
CenterFlag1 <- "N"


if( D5D18Flag == "D5"){
  lower1val <- 60.000
  upper1val <- 73.999
}else{
  lower1val <- 74.001
  upper1val <- 95.001
}

# Get the unique samples in the training data.
GeneID2 <- unique( Train1Raw[ , 2 ] )
n1k <- length( GeneID2 )


Train1 <- data.frame( Genotype = NULL, Sample.Name = NULL, X = NULL, Y = NULL, Ys = NULL, stringsAsFactors = FALSE )
# Create a new response that is standardized
for( k in 1:n1k ){
  Train1Temp <- Train1Raw[ Train1Raw[ , 2 ] == GeneID2[ k ], ]
  Train1s <- ( Train1Temp[ , 5 ] - mean( Train1Temp[ , 5 ] ) )/sd( Train1Temp[ , 5 ] )
  Train1c <- cbind( Train1Temp, Ys = Train1s )
  Train1 <- rbind( Train1, Train1c )
}

Train1 <- na.omit( Train1 )
Genotypes1 <- unique( Train1[,1])

#  Loop over all the genotypes to make a pdf plot for each
n1g <- length( Genotypes1 )
# for( j in 1:n1g ){
#    #Plot the data for each genotype
#   Gene1 <- Genotypes1[ j ]
#   
#   # Grab all the Training sets with type Gene1
#   Train2 <- Train1[ Train1[ , 1 ] == Gene1, ]
#   
#   # Grab the names for the different subjects with type Gene1
#  GeneID2 <- unique( Train2[ , 2 ] )
#   
#   # Get the number of subjects for type Gene1
#   n1a <- length( GeneID2 )
# 
#   pdf( paste("Dre/D5/Plot",D5D18Flag,"_",Gene1,".pdf",sep="") )
#   # Create a NULL plot
#   plot( NULL, 
#         xlim = c( lower1val, upper1val), 
#         ylim = c( 0,10),
#         main = paste(D5D18Flag, Gene1),
#         xlab = "X",
#         ylab = "Y")
#   
#   for( i in 1:n1a ){
# 
#     GeneTest1 <- Train2[ Train2[ , 2 ] == GeneID2[ i ], ]
#     lines( GeneTest1[ , 3 ], GeneTest1[ , 5 ], col = i )
#   }
#   dev.off()
#   
# }  

# Reduce the dataset to the target area:  from 60 to 73.99. Now Only D5 data
Train1Red <- Train1[ Train1$X > lower1val & Train1$X < upper1val, ]
# for( j in 1:n1g ){
#   # Plot the data for each genotype
#   Gene1 <- Genotypes1[ j ]
#   
#   Train1a <- Train1Red[ Train1Red$Genotype == Gene1, ]
#   
#   s1out <- seq(lower1val,upper1val,by = 0.01)
#   s1 <- spline( Train1a$X, Train1a$Ys, xout = s1out, method = "fmm" )
#   
#   # Grab the names for the different subjects with type Gene1
#   GeneID2 <- unique( Train1a[ , 2 ] )
#   
#   # Get the number of subjects for type Gene1
#   n1a <- length( GeneID2 )
#   
#   pdf( paste("Dre/D5/PredictStd",D5D18Flag,"_",Gene1,".pdf",sep="") )
#   # Create a NULL plot
#   plot( NULL, 
#         xlim = c( lower1val, upper1val), 
#         ylim = c( -1, 6 ),
#         main = paste( D5D18Flag, Gene1),
#         xlab = "X",
#         ylab = "Y")
#   
#   for( i in 1:n1a ){
#     
#     GeneTest1 <- Train1a[ Train1a[ , 2 ] == GeneID2[ i ], ]
#     lines( GeneTest1[ , 3 ], GeneTest1[ , 5 ], col = i )
#   }
#   lines( s1$x, s1$y, type = "l" , col = "black", lwd = 3, lty = 2) 
#   dev.off()
# 
# }


# Try to fit the melt curves and build a library of "mean" curves to reference back to.



##########################################################################
##########################################################################
##########################################################################
library(MASS)
library(rpart)
library(e1071)
library( caret )
library( kernlab )


# #please check caret version
# The newer version of caret makes it unable to do predictions
# packageVersion('caret')
#remove this version and the bug
#remove.packages(c('caret'))
#
library(devtools)

# #install Caret Package version 6.0.52, without the bug
#install_version(package='caret',version='6.0-52')
# Say "no" to compilation

# Try LDA just on the individual curves coefficients.
Train1Red1 <- Train1[ Train1$X > lower1val & Train1$X < upper1val, ]
Train1Red <- na.omit( Train1Red1 )
##########################################################################################################################################################################
# Create a container
GenoSplineCoef1 <- data.frame( Gene = "mix", GeneID = "mix", matrix( 0, ncol = 88, nrow = 1 ), stringsAsFactors = FALSE ) #ncol= knots+2
GeneNames1 <- c( 'Gene', 'GeneID', 'Intercept', paste('S',1:87,sep="") ) #1: knots+1
names( GenoSplineCoef1 ) <- GeneNames1

# Get the unique genotypes in the training data.
Train1Red[Train1Red[ ,1] == "mix ",1] <- "mix"
Genotypes1 <- unique( Train1Red[ , 1 ] )
#s2.n.knots <- 86
s2.knots <- c(60.2	,60.3	,60.34619	,60.5	,60.6	,60.7	,60.9	,61	,61.1	,61.2	,61.3	,61.4	,61.61259	,61.8	,62
              ,62.1	,62.3	,62.4	,62.5	,62.8	,62.83298	,62.9	,63.1	,63.4	,63.5	,63.6	,63.8	,63.9	,64.1	,64.2
              ,64.5	,64.6	,64.7	,64.9	,65	,65.1	,65.3	,65.4	,65.58821	,65.7	,65.8	,66	,66.1	,66.2	,66.5
              ,66.8	,66.9	,67.1	,67.3	,67.6	,67.8	,67.9	,68	,68.3	,68.4	,68.6	,68.7	,68.9	,68.97549	,69.03338
              ,69.3	,69.41645	,69.5	,69.7	,70	,70.1	,70.5	,70.6	,70.8	,70.9	,71.1	,71.3	,71.6	,71.7	,72
              ,72.3	,72.43148	,72.6	,72.8	,72.94432	,73.1	,73.2	,73.4	,73.5	,73.65559	,73.8)

#  Loop over all the genotypes to make a pdf plot for each
n1g <- length( Genotypes1 )
for( j in 1:n1g ){
  
  # Grab the genotype
  Gene1 <- Genotypes1[ j ]
  
  # Grab the data associate with the genotype
  Train1a <- Train1Red[ Train1Red$Genotype == Gene1, ]
  
  # Grab the names for the different subjects with type Gene1
  GeneID2 <- unique( Train1a[ , 2 ] )
  
  # Get the number of subjects for type Gene1
  n1a <- length( GeneID2 )
  
  for( i in 1:n1a ){
    # Grab each individual
    GeneTest1 <- Train1a[ Train1a[ , 2 ] == GeneID2[ i ], ]
    
    # Fit the spline to each individual
    data1 <- GeneTest1
    if( CenterFlag1  == "Y" ){
      s2.tmp <- lm( Ys ~ ns( X, knots = s2.knots ), data = data1 )
    }else{
      s2.tmp <- lm( Derivative ~ ns( X, knots = s2.knots ), data = data1 )
    }
    GenoSplineCoef1.tmp <- as.matrix(s2.tmp$coefficients, nrow = 1)
    GenoSplineCoef2.tmp <- data.frame(Gene1, GeneID2[i], t(GenoSplineCoef1.tmp) )
    names( GenoSplineCoef2.tmp ) <- GeneNames1
    GenoSplineCoef1 <- rbind( GenoSplineCoef1, GenoSplineCoef2.tmp )
  }
  
  
}

head(GenoSplineCoef1)

# Remove the dummy row at the top.
GSCF1 <- GenoSplineCoef1[-1,]
GeneNames1 <- c( 'Gene', 'GeneID', 'Intercept')
##########################################################################################################################################################################







# Formula for the SVM
formula1 <- 'factor(Gene) ~ Intercept'
for(i in 4:90){ #n+4
  GeneNames1 <- c( GeneNames1, paste('S',(i-3),sep='') )
  formula1 <- paste( formula1, " + S",(i-3), sep = "" )
}
formula2 <- as.formula( formula1 )
GSCF2 <- data.frame( GSCF1 )
names( GSCF2 ) <- GeneNames1
#GSCF2$Gene <- paste( "G",GSCF2$Gene,sep="")

trctrl <- trainControl(method = "repeatedcv", 
                       number = 10, 
                       repeats = 10,
                       savePredictions = TRUE,
                       classProbs = TRUE)
set.seed(0)

# svm_Linear <- train(formula2, 
#                    data = GSCF2, 
#                     method = "svmLinear",
#                    #tuneGrid = svmTuneGrid,
#                     preProcess = c("center", "scale"),
#                     trControl = trainControl(method = "repeatedcv", repeats = 5, 
#                                             classProbs =  TRUE),
#                     tunelength = 10 )

svm_linear <- svm(formula2 ,
                  data = GSCF2,
                  type = "C-classification",
                  kernel = "linear",
                  cost = 10,
                  na.action = na.omit)

test_pred_svm_linear <- predict( svm_linear, 
                                 newdata = GSCF2)

# predictedProbs <- predict(svm_Linear, newdata = GSCF2 , type = "prob")
# 
# test_pred <- predict( svm_Linear, 
#                       newdata = GSCF2, 
#                       probability = TRUE )

# svm_Radial <- train(formula2, data = GSCF2, method = "svmRadial",
#                     trControl=trctrl,
#                     preProcess = c("center", "scale"),
#                     tuneLength = 10)
# 
# test_predR <- predict( svm_Radial, newdata = GSCF2[,3:44] )

svm_radial <- svm(formula2 ,
                  data = GSCF2,
                  type = "C-classification",
                  kernel = "radial",
                  cost = 10,
                  na.action = na.omit)

test_pred_svm_radial <- predict( svm_radial, 
                                 newdata = GSCF2)


# Do LDA
GSCF3 <- as.matrix( as.data.frame( lapply( GSCF2[,3:90], as.numeric ) ) ) #n+4
GSCF2.lda <- lda( x = GSCF3, grouping = as.factor(GSCF2[,1]))
test_pred_lda <- predict( GSCF2.lda, newdata = GSCF3 )$class

#Couldnt find lda fxn so loaded the library
#library(MASS)

# Do LDA
#GSCF2.qda <- qda( x = GSCF2[ ,3:44], grouping = GSCF2[,1] )
#test_pred_qda <- predict( GSCF2.qda, GSCF2[ ,3:44] )$class


# Evaluate the methods
# SVM Linear
table( GSCF2[,1], test_pred_svm_linear)

Gtable1_svmL <- table( GSCF2[,1], test_pred_svm_linear)
sum(diag(Gtable1_svmL))/sum(Gtable1_svmL)

# SVM Radial
table( GSCF1[,1],  test_pred_svm_radial)

Gtable1R <- table( GSCF2[,1], test_pred_svm_radial)
sum(diag(Gtable1R))/sum(Gtable1R)

# LDA
table( GSCF2[,1],test_pred_lda )

Gtable1lda <- table( GSCF2[,1], test_pred_lda)
sum(diag(Gtable1lda))/sum(Gtable1lda)

save(svm_radial,file = paste(D5D18Flag,"_radial_models.rda",sep = "") )
save(svm_linear, file = paste(D5D18Flag,"_linear_models.rda",sep = "") )

save( GSCF2.lda, file = paste(D5D18Flag,"_LDA_model.rda",sep = "") )
# # Formula for regression tree
# formula1 <- 'as.factor(GSCF1[,1]) ~ GSCF1[,3]'
# for(i in 4:44){
#   formula1 <- paste( formula1, " + GSCF1[,",i,"]", sep = "" )
# }
# formula2 <- as.formula( formula1 )
# 
# GSCF1.tree <- tree( formula2 )
# GSCF1.tree.pred <- predict( GSCF1.tree, as.data.frame(GSCF1[,3:44]) )
# plot( GSCF1.tree )
# text( GSCF1.tree )
# 
# class2 <- rep("0", nrow( GSCF1.tree.pred ))
# for( i in 1:nrow( GSCF1.tree.pred )){
#   class2[i] <- names( which.max( GSCF1.tree.pred[i,] ))
# }
# Gtable2 <- table( GSCF1[,1], class2)
# sum(diag(Gtable2))/sum(Gtable2)
###########################################################################################################
Train1Raw <- Valid1Raw

# Get the unique genotypes in the training data.
GeneID2 <- unique( Train1Raw[ , 2 ] )
n1k <- length( GeneID2 )


Train1 <- data.frame( Genotype = NULL, Sample.Name = NULL, X = NULL, Y = NULL, Ys = NULL )
# Create a new response that is standardized
for( k in 1:n1k ){
  Train1Temp <- Train1Raw[ Train1Raw[ , 2 ] == GeneID2[ k ], ]
  Train1s <- ( Train1Temp[ , 5 ] - mean( Train1Temp[ , 5 ] ) )/sd( Train1Temp[ , 5 ] )
  Train1c <- cbind( Train1Temp, Ys = Train1s )
  Train1 <- rbind( Train1, Train1c )
}

Genotypes1 <- unique( Train1[,1])

#  Loop over all the genotypes to make a pdf plot for each
n1g <- length( Genotypes1 )


# Try LDA just on the individual curves coefficients.
Train1Red1 <- Train1[ Train1$X > lower1val & Train1$X < upper1val, ]
Train1Red <- na.omit( Train1Red1 )

# Create a container
GenoSplineCoef1 <- data.frame( "mix", "mix", matrix( 0, ncol =88, nrow = 1), stringsAsFactors = FALSE  ) #ncol= knots+2
names( GenoSplineCoef1 ) <- GeneNames1


# Get the unique genotypes in the training data.
Train1Red[Train1Red[ ,1] == "mix ",1] <- "mix"
Genotypes1 <- unique( Train1Red[ , 1 ] )
#s2.n.knots <- 86
s2.knots <- c(60.2	,60.3	,60.34619	,60.5	,60.6	,60.7	,60.9	,61	,61.1	,61.2	,61.3	,61.4	,61.61259	,61.8	,62
              ,62.1	,62.3	,62.4	,62.5	,62.8	,62.83298	,62.9	,63.1	,63.4	,63.5	,63.6	,63.8	,63.9	,64.1	,64.2
              ,64.5	,64.6	,64.7	,64.9	,65	,65.1	,65.3	,65.4	,65.58821	,65.7	,65.8	,66	,66.1	,66.2	,66.5
              ,66.8	,66.9	,67.1	,67.3	,67.6	,67.8	,67.9	,68	,68.3	,68.4	,68.6	,68.7	,68.9	,68.97549	,69.03338
              ,69.3	,69.41645	,69.5	,69.7	,70	,70.1	,70.5	,70.6	,70.8	,70.9	,71.1	,71.3	,71.6	,71.7	,72
              ,72.3	,72.43148	,72.6	,72.8	,72.94432	,73.1	,73.2	,73.4	,73.5	,73.65559	,73.8)

#  Loop over all the genotypes to make a pdf plot for each
n1g <- length( Genotypes1 )
for( j in 1:n1g ){
  # Grab the genotype
  Gene1 <- Genotypes1[ j ]
  
  # Grab the data associate with the genotype
  Train1a <- Train1Red[ Train1Red$Genotype == Gene1, ]
  
  # Grab the names for the different subjects with type Gene1
  GeneID2 <- unique( Train1a[ , 2 ] )
  
  # Get the number of subjects for type Gene1
  n1a <- length( GeneID2 )
  
  for( i in 1:n1a ){
    # Grab each individual
    GeneTest1 <- Train1a[ Train1a[ , 2 ] == GeneID2[ i ], ]
    
    # Fit the spline to each individual
    data1 <- GeneTest1
    s2.tmp <- lm( Derivative ~ ns( X, knots = s2.knots ), data = data1 )
    GenoSplineCoef1.tmp <- as.matrix(s2.tmp$coefficients, nrow = 1)
    GenoSplineCoef2.tmp <- data.frame(Gene1, GeneID2[i], t(GenoSplineCoef1.tmp) )
    names(GenoSplineCoef2.tmp) <-  GeneNames1
    GenoSplineCoef1 <- rbind( GenoSplineCoef1, GenoSplineCoef2.tmp )
  }
}

head(GenoSplineCoef1)

# Remove the dummy row at the top.
GSCF1 <- GenoSplineCoef1[-1,]
GeneNames1 <- c( 'Gene', 'GeneID', 'Intercept')

# Formula for the SVM
formula1 <- 'factor(Gene) ~ Intercept'
for(i in 4:90){
  GeneNames1 <- c( GeneNames1, paste('S',(i-3),sep='') )
  formula1 <- paste( formula1, " + S",(i-3), sep = "" )
}
formula2 <- as.formula( formula1 )
GSCF2 <- data.frame( GSCF1 )
names( GSCF2 ) <- GeneNames1
#GSCF2$Gene <- paste( "G",GSCF2$Gene,sep="")

GSCF3 <- as.matrix( as.data.frame( lapply( GSCF2[,3:90], as.numeric ) ) ) # 3:knots +4

test_pred_svm_linear <- predict( svm_linear, 
                                 newdata = GSCF2[,3:90])

test_pred_svm_radial <- predict( svm_radial, 
                                 newdata = GSCF2[,3:90])


# Do LDA
GSCF3 <- as.matrix( as.data.frame( lapply( GSCF2[,3:90], as.numeric ) ) )
# GSCF2.lda <- lda( x = GSCF3, grouping = as.factor(GSCF2[,1]) )
test_pred_lda <- predict( GSCF2.lda, newdata = GSCF2[,3:90] )$class


# Do LDA
#GSCF2.qda <- qda( x = GSCF2[ ,3:44], grouping = GSCF2[,1] )
#test_pred_qda <- predict( GSCF2.qda, GSCF2[ ,3:44] )$class


# Evaluate the methods
# SVM Linear
table( GSCF2[,1], test_pred_svm_linear)

Gtable1_svmL <- table( GSCF2[,1], test_pred_svm_linear)
sum(diag(Gtable1_svmL))/sum(Gtable1_svmL)

# SVM Radial
table( GSCF1[,1],  test_pred_svm_radial)

Gtable1R <- table( GSCF2[,1], test_pred_svm_radial)
sum(diag(Gtable1R))/sum(Gtable1R)

# LDA
table( GSCF2[,1],test_pred_lda )

Gtable1lda <- table( GSCF2[,1], test_pred_lda)
sum(diag(Gtable1lda))/sum(Gtable1lda)

Out1 <- data.frame( GSCF2[,c(2,1)], 
                    LDA_Pred = test_pred_lda, 
                    SVMR_Pred = test_pred_svm_radial, 
                    SVML_Pred = test_pred_svm_linear )
write.csv( Out1, "D5tempout2catSSStage2.csv", row.names = FALSE)


