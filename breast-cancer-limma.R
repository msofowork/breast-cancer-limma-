library(limma)
library(GEOquery)
options(timeout = 680)

gse <- getGEO("GSE42568", GSEMatrix = TRUE, AnnotGPL = TRUE, returnType = "ExpressionSet")
eset <- gse[[1]]

dim(eset)
table(pData(eset)$source_name_ch1)
summary(as.vector(exprs(eset)))
group <- factor(ifelse(grepl("cancer", eset$source_name_ch1),
                       "cancer", "normal"),
                levels = c("normal", "cancer"))
design <- model.matrix(~ group)

fit <- eBayes(lmFit(eset, design), trend = TRUE)
results <- topTable(fit, coef = "groupcancer", number = Inf)

sum(results$adj.P.Val < 0.05 & abs(results$logFC) > 1)
head(results[, c("Gene.symbol", "logFC", "adj.P.Val")], 10)
write.csv(results, "limma_results.csv", row.names = FALSE)

sig <- results$adj.P.Val < 0.05 & abs(results$logFC) > 1
cols <- ifelse(!sig, "grey", ifelse(results$logFC > 0, "red", "blue"))

png("volcano.png", width = 1600, height = 1200, res = 200)
plot(results$logFC, -log10(results$adj.P.Val),
     col = cols, pch = 16, cex = 0.5,
     xlab = "log2 fold change (cancer vs normal)",
     ylab = "-log10 adjusted p-value",
     main = "GSE42568: Breast cancer vs normal")
abline(v = c(-1, 1), h = -log10(0.05), lty = 2)
legend("topright", c("Higher in cancer", "Lower in cancer"),
       col = c("red", "blue"), pch = 16)
dev.off()
