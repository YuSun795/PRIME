library(limma)
library(data.table)

# Read the input filename from the command line argument
args <- commandArgs(trailingOnly=TRUE)
filename <- args[1]
df_final = read.csv(filename)
output_name = args[2]

columns_check = grepl('^R[0-9]',colnames(df_final))

myfit <- limma::lmFit(df_final[,columns_check], method="robust", maxit=1000)
efit <- limma::eBayes(myfit)
# Code to do get FDR (Benjamini Hochberg)
modtest <- limma::topTable(efit, number=nrow(myfit), sort.by='none')
colnames(modtest)[4:5] <- c("pvalue","FDR")
result <- data.frame(cbind(df_final, modtest[,-c(2,6)]))

write.table(result, output_name, sep=",", row.names = FALSE)
