# ==============================================================
# HW01 乳癌良性／惡性分類：LDA / QDA / Linear SVM / RBF-SVM
# 完整分析程式：資料探索 -> 前處理 -> 四種模型 -> 效能比較 -> 補充分析
#
# 沿用課程範例 01_analysis_LDA_QDA_SVM.R 的資料切分與模型設定
# （同一個 seed = 20261018，所以主要結果與範例程式一致），
# 另外加入作業要求的探索圖表，以及案例專屬問題
# 「30 個高度相關特徵如何影響 QDA」所需的補充分析。
# 本程式屬機器學習教學示例，不能作臨床診斷使用。
# --------------------------------------------------------------
# 使用方式：
#   1. install.packages(c("MASS", "e1071"))   # 只需執行一次
#   2. 將工作目錄設為作業資料夾（內含 HW01_Breast_Cancer_Data.csv，
#      或 data/wdbc.csv）。RStudio: Session > Set Working Directory
#   3. source("02_HW01_full_analysis.R", encoding = "UTF-8")
#   所有輸出（CSV / TXT / PNG）自動存入 results/ 資料夾。
# ==============================================================

options(warn = 1)
required <- c("MASS", "e1071")
not_installed <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(not_installed) > 0) {
  stop("Please run install.packages(c(", paste(shQuote(not_installed), collapse = ", "), "))")
}

dir.create("results", showWarnings = FALSE)
sink("results/analysis_report.txt", split = TRUE)   # 同步輸出到螢幕與文字檔

NEG <- "B"      # 陰性：良性
POS <- "M"      # 陽性：惡性（漏判惡性 = False Negative，是最需避免的錯誤）
COL_B <- "#35769A"; COL_M <- "#C45B47"

# --------------------------------------------------------------
# [0] 共用函式
# --------------------------------------------------------------
# 分類指標：Sensitivity = TP/(TP+FN)，Specificity = TN/(TN+FP)
metrics <- function(actual, predicted, positive = POS) {
  actual <- as.character(actual); predicted <- as.character(predicted)
  TP <- sum(actual == positive & predicted == positive)
  FN <- sum(actual == positive & predicted != positive)
  TN <- sum(actual != positive & predicted != positive)
  FP <- sum(actual != positive & predicted == positive)
  div <- function(a, b) if (b == 0) NA_real_ else a / b
  sens <- div(TP, TP + FN); spec <- div(TN, TN + FP)
  prec <- div(TP, TP + FP); f1 <- div(2 * prec * sens, prec + sens)
  c(Accuracy = div(TP + TN, TP + TN + FP + FN), Sensitivity = sens,
    Specificity = spec, Precision = prec, F1 = f1,
    BalancedAccuracy = mean(c(sens, spec), na.rm = TRUE),
    TP = TP, FN = FN, FP = FP, TN = TN)
}

# 分層抽樣：每一類各取 80% 作訓練集
strat_split <- function(y, frac = 0.8) {
  unlist(lapply(split(seq_along(y), y), function(ii)
    sample(ii, size = floor(length(ii) * frac))), use.names = FALSE)
}

# Box's M 檢定（檢查各類別共變異數矩陣是否相等；QDA 不需要此假設，LDA 需要）
box_m <- function(X, g) {
  g <- droplevels(g); k <- nlevels(g); p <- ncol(X)
  n_i <- as.numeric(table(g)); N <- sum(n_i)
  S_i <- lapply(levels(g), function(l) cov(X[g == l, , drop = FALSE]))
  Sp <- Reduce(`+`, Map(function(S, n) (n - 1) * S, S_i, n_i)) / (N - k)
  M <- (N - k) * log(det(Sp)) - sum(mapply(function(S, n) (n - 1) * log(det(S)), S_i, n_i))
  c1 <- (sum(1 / (n_i - 1)) - 1 / (N - k)) * (2 * p^2 + 3 * p - 1) / (6 * (p + 1) * (k - 1))
  stat <- M * (1 - c1); df <- p * (p + 1) * (k - 1) / 2
  c(ChiSq = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE))
}

# 條件數：最大特徵值 / 最小特徵值（越大代表矩陣越接近奇異、反矩陣越不穩定）
kappa_of <- function(S) { ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values; max(ev) / min(ev) }

# --------------------------------------------------------------
# [1] 讀取資料
# --------------------------------------------------------------
cands <- c("HW01_Breast_Cancer_Data.csv", file.path("data", "wdbc.csv"),
           file.path("data", "real_data.csv"), file.path("data", "HW01_Breast_Cancer_Data.csv"))
file_in <- cands[file.exists(cands)][1]
if (is.na(file_in)) stop("Data file not found. Put HW01_Breast_Cancer_Data.csv in the working directory.")
raw <- read.csv(file_in, check.names = TRUE, stringsAsFactors = FALSE,
                na.strings = c("", "NA", "?"), fileEncoding = "UTF-8-BOM")
if (!"Class" %in% names(raw)) stop("Column 'Class' not found")
raw$Class <- factor(as.character(raw$Class), levels = c(NEG, POS))
if (anyNA(raw$Class)) stop("Class has unrecognised labels")
cat("Data file:", file_in, "\n")

# --------------------------------------------------------------
# [2] 資料探索與描述（EDA）
# --------------------------------------------------------------
cat("\n==================== [A] Data exploration ====================\n")
pred_names <- setdiff(names(raw), "Class")
cat("Samples:", nrow(raw), "; predictors:", length(pred_names), "\n")
cls_tab <- table(raw$Class)
cat("Class counts:\n"); print(cls_tab)
cat("Class proportions:\n"); print(round(prop.table(cls_tab), 4))
cat("Total missing values:", sum(is.na(raw)), "\n")
cat("Columns with missing values:", sum(colSums(is.na(raw)) > 0), "\n")
cat("Duplicated rows:", sum(duplicated(raw)), "\n")

# 重要預測變數在兩組中的分布（平均數、標準差、效果量、檢定）
key_vars <- c("mean_radius", "mean_texture", "mean_area", "mean_concavity",
              "mean_concave_points", "worst_radius")
key_tab <- do.call(rbind, lapply(key_vars, function(v) {
  b <- raw[[v]][raw$Class == NEG]; m <- raw[[v]][raw$Class == POS]
  sp <- sqrt(((length(b) - 1) * var(b) + (length(m) - 1) * var(m)) / (length(b) + length(m) - 2))
  data.frame(Variable = v, B_mean = mean(b), B_sd = sd(b), M_mean = mean(m), M_sd = sd(m),
             Cohens_d = (mean(m) - mean(b)) / sp,
             p_Welch = t.test(m, b)$p.value,
             p_Wilcoxon = suppressWarnings(wilcox.test(m, b)$p.value))
}))
cat("\nKey predictors by class (M = malignant, B = benign):\n")
print(key_tab, digits = 4, row.names = FALSE)
write.csv(key_tab, "results/eda_key_variables.csv", row.names = FALSE, fileEncoding = "UTF-8")

# 圖 1：類別比例 + 5 個重要變數的箱形圖
png("results/fig1_eda.png", width = 1800, height = 1100, res = 170)
par(mfrow = c(2, 3), mar = c(3.6, 4.2, 2.6, 0.8), mgp = c(2.3, 0.7, 0))
bp <- barplot(cls_tab, col = c(COL_B, COL_M), ylim = c(0, max(cls_tab) * 1.2),
              main = "(a) Class balance", ylab = "Count", names.arg = c("Benign (B)", "Malignant (M)"))
text(bp, cls_tab, labels = paste0(cls_tab, " (", round(100 * prop.table(cls_tab), 1), "%)"), pos = 3, cex = 0.95)
plot_vars <- c("mean_radius", "mean_texture", "mean_area", "mean_concavity", "worst_radius")
for (i in seq_along(plot_vars)) {
  v <- plot_vars[i]
  boxplot(raw[[v]] ~ raw$Class, col = c(COL_B, COL_M), names = c("B", "M"), xlab = "",
          ylab = "", main = paste0("(", letters[i + 1], ") ", sub("_", " ", v)), outpch = 20, outcex = 0.6)
}
dev.off()

# 相關性：30 個特徵彼此高度相關
cm_all <- cor(raw[, pred_names])
ut <- which(upper.tri(cm_all), arr.ind = TRUE)
r_ut <- cm_all[ut]
top_i <- which.max(abs(r_ut))
cat("\nCorrelation among the 30 predictors (", length(r_ut), " pairs):\n", sep = "")
cat("  max |r| =", round(abs(r_ut[top_i]), 4), "between", pred_names[ut[top_i, 1]], "and", pred_names[ut[top_i, 2]], "\n")
cat("  pairs with |r| > 0.9:", sum(abs(r_ut) > 0.9), "; |r| > 0.8:", sum(abs(r_ut) > 0.8),
    "; median |r|:", round(median(abs(r_ut)), 3), "\n")

# --------------------------------------------------------------
# [3] 資料前處理：先切分，再用「訓練資料」估計所有處理參數
# --------------------------------------------------------------
cat("\n==================== [B] Preprocessing ====================\n")
set.seed(20261018)                            # 與課程範例相同的 seed
train_idx <- strat_split(raw$Class, 0.8)      # 分層抽樣 80% / 20%
test_idx <- setdiff(seq_len(nrow(raw)), train_idx)
train_y <- droplevels(raw$Class[train_idx])
test_y <- factor(raw$Class[test_idx], levels = levels(raw$Class))
cat("Train:", length(train_idx), "(B =", sum(train_y == NEG), ", M =", sum(train_y == POS), ")\n")
cat("Test :", length(test_idx), "(B =", sum(test_y == NEG), ", M =", sum(test_y == POS), ")\n")

# 數值設計矩陣（只含預測變數；Class 不參與建模）
x_df <- raw[setdiff(names(raw), c("Class", "ID", "PatientID"))]
x_mf <- model.frame(~ . - 1, data = x_df, na.action = na.pass)
X <- model.matrix(~ . - 1, data = x_mf)
X_train <- X[train_idx, , drop = FALSE]
X_test <- X[test_idx, , drop = FALSE]

# 以「訓練資料」的中位數填補遺漏值，測試資料沿用同一填補值（本資料沒有遺漏值）
for (j in seq_len(ncol(X_train))) {
  med_j <- median(X_train[, j], na.rm = TRUE)
  if (!is.finite(med_j)) med_j <- 0
  X_train[is.na(X_train[, j]), j] <- med_j
  X_test[is.na(X_test[, j]), j] <- med_j
}
# 刪除訓練集中的常數欄位
variances <- apply(X_train, 2, var)
keep <- which(is.finite(variances) & variances > 1e-10)
X_train <- X_train[, keep, drop = FALSE]; X_test <- X_test[, keep, drop = FALSE]
cat("Predictors kept:", ncol(X_train), "\n")

# PCA：只用訓練集估計（含標準化），測試集只做投影
K <- 5L                                       # 與課程範例相同：取前 5 個主成分
pca <- prcomp(X_train, center = TRUE, scale. = TRUE)
S_train_all <- pca$x                          # 訓練集全部主成分分數
S_test_all <- predict(pca, newdata = X_test)  # 測試集投影
var_exp <- pca$sdev^2 / sum(pca$sdev^2)
cat("PCA variance explained (first 10 PCs, %):\n"); print(round(100 * var_exp[1:10], 2))
cat("Cumulative variance of first", K, "PCs:", round(100 * sum(var_exp[1:K]), 2), "%\n")
cat("PCs needed for 90% / 95% / 99% variance:",
    which(cumsum(var_exp) >= 0.90)[1], "/", which(cumsum(var_exp) >= 0.95)[1], "/",
    which(cumsum(var_exp) >= 0.99)[1], "\n")
train_PC <- as.data.frame(S_train_all[, 1:K]); test_PC <- as.data.frame(S_test_all[, 1:K])
names(train_PC) <- names(test_PC) <- paste0("PC", 1:K)
train_dat <- data.frame(Class = train_y, train_PC)
test_dat <- data.frame(Class = test_y, test_PC)

# 圖 2：(a) 相關係數熱圖 (b) 陡坡圖 (c) PC1-PC2 散布圖
png("results/fig2_corr_pca.png", width = 2400, height = 850, res = 170)
layout(matrix(1:3, nrow = 1), widths = c(1.45, 1, 1))
par(mgp = c(2.3, 0.7, 0))
ord <- hclust(as.dist(1 - abs(cm_all)))$order
cm_ord <- cm_all[ord, ord]
short <- sub("concave_points", "concpts", sub("compactness", "compact", sub("smoothness", "smooth",
         sub("fractal_dimension", "fractal", sub("perimeter", "perim", pred_names)))))
par(mar = c(7.8, 7.8, 2.6, 0.6))
image(1:30, 1:30, cm_ord[, 30:1], zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
      col = colorRampPalette(c("#2B6A99", "white", "#C45B47"))(41), main = "(a) Correlation of 30 predictors")
axis(1, at = 1:30, labels = short[ord], las = 2, cex.axis = 0.62, tick = FALSE, line = -0.6)
axis(2, at = 1:30, labels = rev(short[ord]), las = 2, cex.axis = 0.62, tick = FALSE, line = -0.6)
box()
par(mar = c(4, 4.2, 2.6, 4.2))
plot(1:15, 100 * var_exp[1:15], type = "b", pch = 19, col = COL_B, xlab = "Principal component",
     ylab = "Variance explained (%)", main = "(b) Scree plot (training set)")
par(new = TRUE)
plot(1:15, 100 * cumsum(var_exp)[1:15], type = "l", lty = 2, col = COL_M, axes = FALSE, xlab = "", ylab = "", ylim = c(0, 100))
axis(4, col.axis = COL_M, col = COL_M); mtext("Cumulative (%)", side = 4, line = 2.4, col = COL_M, cex = 0.8)
abline(v = K, lty = 3, col = "grey50")
par(mar = c(4, 4.2, 2.6, 1))
plot(train_PC$PC1, train_PC$PC2, col = ifelse(train_y == POS, COL_M, COL_B), pch = 19, cex = 0.6,
     xlab = paste0("PC1 (", round(100 * var_exp[1], 1), "%)"), ylab = paste0("PC2 (", round(100 * var_exp[2], 1), "%)"),
     main = "(c) Training set in PC1-PC2")
legend("topright", legend = c("Benign (B)", "Malignant (M)"), col = c(COL_B, COL_M), pch = 19, bty = "n", cex = 0.9)
dev.off()

# --------------------------------------------------------------
# [4] LDA / QDA 假設檢查（在前 5 個主成分上，僅使用訓練資料）
# --------------------------------------------------------------
cat("\n==================== [C] Assumption checks (training set) ====================\n")
chk <- do.call(rbind, lapply(1:K, function(j) {
  b <- train_PC[[j]][train_y == NEG]; m <- train_PC[[j]][train_y == POS]
  data.frame(PC = paste0("PC", j), sd_B = sd(b), sd_M = sd(m), sd_ratio_M_over_B = sd(m) / sd(b),
             Shapiro_p_B = shapiro.test(b)$p.value, Shapiro_p_M = shapiro.test(m)$p.value)
}))
print(chk, digits = 3, row.names = FALSE)
write.csv(chk, "results/assumption_checks_pc5.csv", row.names = FALSE, fileEncoding = "UTF-8")
bm5 <- box_m(as.matrix(train_PC), train_y)
bm30 <- box_m(S_train_all, train_y)
cat("Box's M (equal covariance matrices), 5 PCs :  chi2 =", round(bm5["ChiSq"], 1), ", df =", bm5["df"], ", p =", signif(bm5["p_value"], 3), "\n")
cat("Box's M (equal covariance matrices), 30 vars: chi2 =", round(bm30["ChiSq"], 1), ", df =", bm30["df"], ", p =", signif(bm30["p_value"], 3), "\n")

# --------------------------------------------------------------
# [5] 配適四種模型（只接觸訓練資料；與課程範例設定相同）
# --------------------------------------------------------------
cat("\n==================== [D] Model fitting and test performance ====================\n")
fit_lda <- MASS::lda(Class ~ ., data = train_dat)
fit_qda <- MASS::qda(Class ~ ., data = train_dat)
fit_linear <- e1071::svm(Class ~ ., data = train_dat, kernel = "linear", cost = 1, scale = TRUE)
fit_rbf <- e1071::svm(Class ~ ., data = train_dat, kernel = "radial", cost = 1, gamma = 1 / K, scale = TRUE)
cat("SVM settings: Linear cost = 1; RBF cost = 1, gamma = 1/K =", 1 / K, "\n")
cat("Support vectors: Linear =", fit_linear$tot.nSV, "; RBF =", fit_rbf$tot.nSV, "(of", nrow(train_dat), "training samples)\n")

predictions <- list(
  LDA = predict(fit_lda, newdata = test_dat)$class,
  QDA = predict(fit_qda, newdata = test_dat)$class,
  SVM_Linear = predict(fit_linear, newdata = test_dat),
  SVM_RBF = predict(fit_rbf, newdata = test_dat)
)
score_tbl <- do.call(rbind, lapply(predictions, function(z) metrics(test_y, z)))
score_tbl <- data.frame(Method = rownames(score_tbl), score_tbl, row.names = NULL, check.names = FALSE)
cat("\nTest-set metrics (positive class = M):\n"); print(score_tbl, row.names = FALSE, digits = 4)
for (nm in names(predictions)) {
  cat("\nConfusion matrix:", nm, "\n")
  print(table(Actual = factor(test_y, levels = c(NEG, POS)), Predicted = factor(predictions[[nm]], levels = c(NEG, POS))))
}
write.csv(score_tbl, "results/model_metrics.csv", row.names = FALSE, fileEncoding = "UTF-8")
# 測試集只有 115 筆：以精確二項分配（Clopper-Pearson）估 95% 信賴區間，呈現單次切分的不確定性
ci_of <- function(x, n) round(binom.test(x, n)$conf.int[1:2], 3)
ci_tbl <- do.call(rbind, lapply(seq_len(nrow(score_tbl)), function(i) {
  s <- score_tbl[i, ]
  a <- ci_of(s$TP + s$TN, s$TP + s$TN + s$FP + s$FN); se <- ci_of(s$TP, s$TP + s$FN); sp <- ci_of(s$TN, s$TN + s$FP)
  data.frame(Method = s$Method, Acc_lo = a[1], Acc_hi = a[2], Sens_lo = se[1], Sens_hi = se[2], Spec_lo = sp[1], Spec_hi = sp[2])
}))
cat("\n95% exact binomial confidence intervals (single test split):\n"); print(ci_tbl, row.names = FALSE)
write.csv(ci_tbl, "results/model_metrics_ci.csv", row.names = FALSE, fileEncoding = "UTF-8")
pred_csv <-data.frame(RowID = test_idx, Actual = as.character(test_y))
for (nm in names(predictions)) pred_csv[[nm]] <- as.character(predictions[[nm]])
write.csv(pred_csv, "results/test_predictions.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("\nMisclassified test rows (RowID = row number in the data file):\n")
wrong <- pred_csv[rowSums(pred_csv[, names(predictions)] != pred_csv$Actual) > 0, ]
print(wrong, row.names = FALSE)

# --------------------------------------------------------------
# [6] 案例專屬分析：高度相關特徵與 QDA 的共變異數估計
# --------------------------------------------------------------
cat("\n==================== [E] Correlated features and QDA ====================\n")
Z_train <- scale(X_train)                                   # 訓練集標準化
ev_train <- eigen(cor(X_train), symmetric = TRUE, only.values = TRUE)$values
cat("Training correlation matrix: largest eigenvalue =", round(max(ev_train), 3),
    "; smallest eigenvalue =", signif(min(ev_train), 3), "; condition number =", round(max(ev_train) / min(ev_train)), "\n")
# QDA 需要「各類別自己的」共變異數矩陣；條件數越大，反矩陣與 log-determinant 越不穩定
cat("Within-class covariance matrix condition number (30 original standardised features): B =",
    round(kappa_of(cov(Z_train[train_y == NEG, ]))), "; M =", round(kappa_of(cov(Z_train[train_y == POS, ]))), "\n")
cat("Within-class covariance matrix condition number (first 5 PCs):                       B =",
    round(kappa_of(cov(S_train_all[train_y == NEG, 1:K])), 1), "; M =",
    round(kappa_of(cov(S_train_all[train_y == POS, 1:K])), 1), "\n")
npar <- function(p) 2 * p + 2 * p * (p + 1) / 2            # QDA：兩個均值向量 + 兩個共變異數矩陣
cat("QDA free parameters: p = 30 ->", npar(30), "; p = 5 ->", npar(5), "; training samples =", nrow(train_dat), "\n")

# 在同一組訓練/測試切分上，比較 QDA 使用前 k 個主成分的表現
# （k = 30 等同使用全部 30 個原始特徵：PCA 為可逆線性轉換，QDA 預測結果不變）
k_list <- c(2, 3, 5, 8, 10, 15, 20, 25, 30)
fit_qda_k <- function(k, S_tr, S_te, ytr, yte) {
  dtr <- data.frame(Class = ytr, S_tr[, 1:k, drop = FALSE]); dte <- data.frame(S_te[, 1:k, drop = FALSE])
  names(dtr)[-1] <- names(dte) <- paste0("PC", 1:k)
  tryCatch(predict(MASS::qda(Class ~ ., data = dtr), newdata = dte)$class, error = function(e) NULL)
}
qda_dim <- do.call(rbind, lapply(k_list, function(k) {
  pr <- fit_qda_k(k, S_train_all, S_test_all, train_y, test_y)
  mt <- if (is.null(pr)) setNames(rep(NA_real_, 10), names(metrics(test_y, test_y))) else metrics(test_y, pr)
  data.frame(k = k, QDA_params = npar(k),
             kappa_B = kappa_of(cov(S_train_all[train_y == NEG, 1:k, drop = FALSE])),
             kappa_M = kappa_of(cov(S_train_all[train_y == POS, 1:k, drop = FALSE])),
             as.data.frame(t(mt))[, c("Accuracy", "Sensitivity", "Specificity", "FN", "FP")])
}))
cat("\nQDA on the first k PCs (single split):\n"); print(qda_dim, digits = 4, row.names = FALSE)
write.csv(qda_dim, "results/qda_dimension_single_split.csv", row.names = FALSE, fileEncoding = "UTF-8")
# LDA 使用全部 30 個特徵作對照
pr_lda30 <- predict(MASS::lda(Class ~ ., data = data.frame(Class = train_y, S_train_all)), newdata = data.frame(S_test_all))$class
cat("\nLDA on all 30 features (single split):\n"); print(round(metrics(test_y, pr_lda30), 4))

# --------------------------------------------------------------
# [7] 重複隨機切分：單次切分的結果有隨機變異，這裡重複 200 次
#     每次都重新「先切分、再於訓練集估計標準化與 PCA」，流程與主分析完全相同
# --------------------------------------------------------------
cat("\n==================== [F] Repeated stratified splits (200 reps) ====================\n")
set.seed(777)
R_REP <- 200
rep_res <- vector("list", R_REP)
for (r in seq_len(R_REP)) {
  tr <- strat_split(raw$Class, 0.8); te <- setdiff(seq_len(nrow(raw)), tr)
  ytr <- droplevels(raw$Class[tr]); yte <- factor(raw$Class[te], levels = levels(raw$Class))
  Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
  kp <- which(apply(Xtr, 2, var) > 1e-10); Xtr <- Xtr[, kp, drop = FALSE]; Xte <- Xte[, kp, drop = FALSE]
  pc <- prcomp(Xtr, center = TRUE, scale. = TRUE)
  Str <- pc$x; Ste <- predict(pc, newdata = Xte)
  dtr <- data.frame(Class = ytr, Str[, 1:K]); dte <- data.frame(Ste[, 1:K]); names(dtr)[-1] <- names(dte) <- paste0("PC", 1:K)
  prs <- list(
    LDA = predict(MASS::lda(Class ~ ., data = dtr), newdata = dte)$class,
    QDA = predict(MASS::qda(Class ~ ., data = dtr), newdata = dte)$class,
    SVM_Linear = predict(e1071::svm(Class ~ ., data = dtr, kernel = "linear", cost = 1, scale = TRUE), newdata = dte),
    SVM_RBF = predict(e1071::svm(Class ~ ., data = dtr, kernel = "radial", cost = 1, gamma = 1 / K, scale = TRUE), newdata = dte))
  rows <- lapply(names(prs), function(nm) data.frame(rep = r, Method = nm, t(metrics(yte, prs[[nm]]))))
  for (k in k_list) {
    pr <- fit_qda_k(k, Str, Ste, ytr, yte)
    if (!is.null(pr)) rows[[length(rows) + 1]] <- data.frame(rep = r, Method = paste0("QDA_k", k), t(metrics(yte, pr)))
  }
  rep_res[[r]] <- do.call(rbind, rows)
}
rep_all <- do.call(rbind, rep_res)
agg <- function(f) aggregate(rep_all[[f]], list(Method = rep_all$Method), function(z) c(mean = mean(z, na.rm = TRUE), sd = sd(z, na.rm = TRUE)))
rep_sum <- data.frame(Method = unique(rep_all$Method))
for (f in c("Accuracy", "Sensitivity", "Specificity", "Precision", "F1", "FN", "FP")) {
  a <- agg(f); rep_sum[[paste0(f, "_mean")]] <- a$x[match(rep_sum$Method, a$Method), "mean"]
  rep_sum[[paste0(f, "_sd")]] <- a$x[match(rep_sum$Method, a$Method), "sd"]
}
cat("\nMean (sd) over", R_REP, "random 80/20 splits:\n"); print(rep_sum, digits = 4, row.names = FALSE)
write.csv(rep_sum, "results/repeated_splits_summary.csv", row.names = FALSE, fileEncoding = "UTF-8")
# 配對差異：同一組切分下兩種方法相減（mean 差、標準誤、95% 區間、成對 t 檢定 p 值）
pair_diff <- function(m1, m2, f) {
  a <- rep_all[rep_all$Method == m1, ]; b <- rep_all[rep_all$Method == m2, ]
  d <- a[[f]] - b[[f]]; se <- sd(d) / sqrt(length(d)); tt <- t.test(d)
  data.frame(Comparison = paste(m1, "-", m2), Metric = f, MeanDiff = mean(d), SE = se,
             CI_lo = tt$conf.int[1], CI_hi = tt$conf.int[2], p_value = tt$p.value)
}
pd <- rbind(pair_diff("QDA", "LDA", "Sensitivity"), pair_diff("QDA", "LDA", "Accuracy"),
            pair_diff("SVM_Linear", "QDA", "Accuracy"), pair_diff("SVM_RBF", "SVM_Linear", "Accuracy"),
            pair_diff("QDA_k5", "QDA_k30", "Accuracy"), pair_diff("QDA_k5", "QDA_k30", "Specificity"),
            pair_diff("QDA_k5", "QDA_k30", "Sensitivity"), pair_diff("QDA_k10", "QDA_k30", "Accuracy"))
cat("\nPaired differences over the same", R_REP, "splits:\n"); print(pd, digits = 4, row.names = FALSE)
write.csv(pd, "results/paired_differences.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(rep_all, "results/repeated_splits_detail.csv", row.names = FALSE, fileEncoding = "UTF-8")

# --------------------------------------------------------------
# [8] 超參數：僅在訓練集內做 5-fold 交叉驗證，測試集不參與選參數
# --------------------------------------------------------------
cat("\n==================== [G] SVM tuning with 5-fold CV (training set only) ====================\n")
set.seed(2026)
tc <- e1071::tune.control(cross = 5)
tune_lin <- e1071::tune.svm(Class ~ ., data = train_dat, kernel = "linear", cost = c(0.01, 0.1, 1, 10, 100), tunecontrol = tc)
tune_rbf <- e1071::tune.svm(Class ~ ., data = train_dat, kernel = "radial", cost = c(0.1, 1, 10, 100),
                            gamma = c(0.01, 0.05, 0.2, 1), tunecontrol = tc)
cat("Linear SVM CV error by cost:\n"); print(tune_lin$performances[, c("cost", "error")], row.names = FALSE)
cat("RBF SVM CV error by (cost, gamma):\n"); print(tune_rbf$performances[, c("cost", "gamma", "error")], row.names = FALSE)
cat("Best Linear: cost =", tune_lin$best.parameters$cost, "; best RBF: cost =", tune_rbf$best.parameters$cost,
    ", gamma =", tune_rbf$best.parameters$gamma, "\n")
tuned_pred <- list(SVM_Linear_tuned = predict(tune_lin$best.model, newdata = test_dat),
                   SVM_RBF_tuned = predict(tune_rbf$best.model, newdata = test_dat))
tuned_tbl <- do.call(rbind, lapply(tuned_pred, function(z) metrics(test_y, z)))
tuned_tbl <- data.frame(Method = rownames(tuned_tbl), tuned_tbl, row.names = NULL, check.names = FALSE)
cat("\nTuned SVMs evaluated once on the test set:\n"); print(tuned_tbl, row.names = FALSE, digits = 4)
write.csv(rbind(data.frame(Model = "Linear", tune_lin$performances[, c("cost", "error")], gamma = NA)[, c("Model", "cost", "gamma", "error")],
                data.frame(Model = "RBF", tune_rbf$performances[, c("cost", "gamma", "error")])),
          "results/svm_tuning_cv.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tuned_tbl, "results/model_metrics_tuned_svm.csv", row.names = FALSE, fileEncoding = "UTF-8")

# --------------------------------------------------------------
# [9] 圖 3：模型表現比較；圖 4：QDA 與主成分數
# --------------------------------------------------------------
png("results/fig3_model_comparison.png", width = 2000, height = 850, res = 170)
par(mfrow = c(1, 2), mar = c(4, 4.2, 2.8, 1), mgp = c(2.3, 0.7, 0))
cols3 <- c("#35769A", COL_M, "#67A692")
mm <- t(as.matrix(score_tbl[, c("Accuracy", "Sensitivity", "Specificity")]))
bp <- barplot(mm, beside = TRUE, ylim = c(0, 1.3), yaxt = "n", names.arg = gsub("_", "-", score_tbl$Method), col = cols3,
              main = "(a) Single split (test set, n = 115)", ylab = "Metric value", cex.names = 0.9)
axis(2, at = seq(0, 1, 0.2))
text(bp, mm, labels = sprintf("%.3f", mm), pos = 3, cex = 0.6, srt = 90, offset = 0.5, xpd = NA)
legend("top", legend = rownames(mm), fill = cols3, bty = "n", cex = 0.85, horiz = TRUE)
meths4 <- c("LDA", "QDA", "SVM_Linear", "SVM_RBF")
sens_list <- lapply(meths4, function(m) rep_all$Sensitivity[rep_all$Method == m])
boxplot(sens_list, names = gsub("_", "-", meths4), col = "#E8C9C2", border = COL_M, outpch = 20, outcex = 0.6,
        main = paste0("(b) Sensitivity over ", R_REP, " random splits"), ylab = "Sensitivity (recall of M)")
points(seq_along(meths4), sapply(sens_list, mean), pch = 18, cex = 1.4, col = "black")
legend("bottomright", legend = "mean", pch = 18, bty = "n", cex = 0.85)
dev.off()

png("results/fig4_qda_dimension.png", width = 2000, height = 800, res = 170)
par(mfrow = c(1, 2), mar = c(4, 4.4, 2.8, 1), mgp = c(2.3, 0.7, 0))
qk <- rep_sum[grepl("^QDA_k", rep_sum$Method), ]
qk$k <- as.numeric(sub("QDA_k", "", qk$Method)); qk <- qk[order(qk$k), ]
plot(qk$k, qk$Accuracy_mean, type = "b", pch = 19, col = COL_B, ylim = c(0.88, 1), xlab = "Number of leading PCs used by QDA (k)",
     ylab = "Mean test metric (200 splits)", main = "(a) QDA performance vs. dimension")
lines(qk$k, qk$Sensitivity_mean, type = "b", pch = 17, col = COL_M)
lines(qk$k, qk$Specificity_mean, type = "b", pch = 15, col = "#67A692")
legend("bottomright", legend = c("Accuracy", "Sensitivity", "Specificity"), col = c(COL_B, COL_M, "#67A692"), pch = c(19, 17, 15), lty = 1, bty = "n", cex = 0.85)
matplot(qda_dim$k, log10(cbind(qda_dim$kappa_B, qda_dim$kappa_M)), type = "b", pch = c(19, 17), lty = 1, col = c(COL_B, COL_M),
        xlab = "Number of leading PCs (k)", ylab = expression(log[10]~"condition number (lambda max / min)"),
        main = "(b) Within-class covariance matrix")
legend("topleft", legend = c("Benign (B)", "Malignant (M)"), col = c(COL_B, COL_M), pch = c(19, 17), lty = 1, bty = "n", cex = 0.85)
dev.off()

cat("\nDone. Results saved in results/ (CSV, TXT and PNG).\n")
cat("Reminder: model performance on this data set does not imply clinical diagnostic validity.\n")
sink()
