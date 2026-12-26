options(error = NULL)
rm(list = ls())

pkgs <- c("ggplot2", "nnet", "neuralnet", "e1071")
missing_pkgs <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, dependencies = TRUE)
}

library(ggplot2)
library(nnet)
library(neuralnet)
library(e1071)

if (file.exists("HAM10000_metadata.csv")) {
  data_path <- "HAM10000_metadata.csv"
} else {
  data_path <- file.choose()
}
out_dir <- file.path(dirname(normalizePath(data_path)), "output")
dir.create(out_dir, showWarnings = FALSE)

raw_data <- read.csv(data_path, stringsAsFactors = FALSE)
head(raw_data)
str(raw_data)
summary(raw_data)
colSums(is.na(raw_data))
table(raw_data$dx)

ham_df <- raw_data
ham_df <- ham_df[!duplicated(ham_df$lesion_id), ]
ham_df <- ham_df[!is.na(ham_df$age), ]
ham_df <- ham_df[ham_df$sex != "unknown" & ham_df$localization != "unknown", ]
ham_df$localization[ham_df$localization %in% c("acral", "genital", "hand", "ear")] <- "other"
ham_df$class <- ifelse(ham_df$dx %in% c("mel", "bcc", "akiec"), "Malignant", "Benign")
ham_df$class <- factor(ham_df$class, levels = c("Benign", "Malignant"))
ham_df$sex <- factor(ham_df$sex)
ham_df$localization <- factor(ham_df$localization)
ham_df$dx <- factor(ham_df$dx)
ham_df$dx_type <- factor(ham_df$dx_type)

write.csv(ham_df, file.path(out_dir, "HAM10000_cleaned.csv"), row.names = FALSE)
cat("Rows before cleaning:", nrow(raw_data), "\n")
cat("Rows after cleaning:", nrow(ham_df), "\n")
table(ham_df$class)
prop.table(table(ham_df$class))

save_plot <- function(p, name) {
  print(p)
  ggsave(file.path(out_dir, name), plot = p, width = 7, height = 4.5, dpi = 300)
}

p1 <- ggplot(ham_df, aes(x = class, fill = class)) +
  geom_bar() +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.3) +
  labs(title = "Benign vs Malignant Lesions", x = "Class", y = "Count") +
  theme_minimal()
save_plot(p1, "fig1_class_distribution.png")

p2 <- ggplot(ham_df, aes(x = reorder(dx, dx, function(x) -length(x)), fill = dx)) +
  geom_bar() +
  labs(title = "Distribution of Diagnosis Types", x = "Diagnosis", y = "Count") +
  theme_minimal()
save_plot(p2, "fig2_dx_distribution.png")

p3 <- ggplot(ham_df, aes(x = age, fill = class)) +
  geom_histogram(bins = 25, alpha = 0.7, position = "identity") +
  labs(title = "Age Distribution by Class", x = "Age", y = "Count") +
  theme_minimal()
save_plot(p3, "fig3_age_histogram.png")

p4 <- ggplot(ham_df, aes(x = class, y = age, fill = class)) +
  geom_boxplot() +
  labs(title = "Age by Class", x = "Class", y = "Age") +
  theme_minimal()
save_plot(p4, "fig4_age_boxplot.png")

p5 <- ggplot(ham_df, aes(x = sex, fill = class)) +
  geom_bar(position = "dodge") +
  labs(title = "Sex vs Class", x = "Sex", y = "Count") +
  theme_minimal()
save_plot(p5, "fig5_sex_vs_class.png")

p6 <- ggplot(ham_df, aes(x = localization, fill = class)) +
  geom_bar(position = "fill") +
  coord_flip() +
  labs(title = "Proportion of Class by Localization", x = "Localization", y = "Proportion") +
  theme_minimal()
save_plot(p6, "fig6_localization_vs_class.png")

p7 <- ggplot(ham_df, aes(x = dx_type, fill = class)) +
  geom_bar(position = "dodge") +
  labs(title = "Diagnosis Method vs Class", x = "Diagnosis Method", y = "Count") +
  theme_minimal()
save_plot(p7, "fig7_dxtype_vs_class.png")

aggregate(age ~ class, data = ham_df, FUN = function(x) c(mean = mean(x), sd = sd(x)))
table(ham_df$sex, ham_df$class)
table(ham_df$localization, ham_df$class)

model_df <- ham_df[, c("age", "sex", "localization", "class")]

set.seed(123)
idx <- sample(1:nrow(model_df), 0.8 * nrow(model_df))
train_data <- model_df[idx, ]
test_data <- model_df[-idx, ]

age_mean <- mean(train_data$age)
age_sd <- sd(train_data$age)
train_data$age <- (train_data$age - age_mean) / age_sd
test_data$age <- (test_data$age - age_mean) / age_sd

minor <- train_data[train_data$class == "Malignant", ]
major <- train_data[train_data$class == "Benign", ]
extra <- minor[sample(1:nrow(minor), nrow(major) - nrow(minor), replace = TRUE), ]
train_bal <- rbind(train_data, extra)
train_bal <- train_bal[sample(1:nrow(train_bal)), ]
table(train_bal$class)

get_metrics <- function(pred, actual) {
  pred <- factor(pred, levels = c("Benign", "Malignant"))
  cm <- table(Predicted = pred, Actual = actual)
  TP <- cm["Malignant", "Malignant"]
  TN <- cm["Benign", "Benign"]
  FP <- cm["Malignant", "Benign"]
  FN <- cm["Benign", "Malignant"]
  acc <- (TP + TN) / sum(cm)
  sens <- TP / (TP + FN)
  spec <- TN / (TN + FP)
  prec <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
  f1 <- ifelse((prec + sens) == 0, 0, 2 * prec * sens / (prec + sens))
  list(cm = cm, metrics = c(Accuracy = acc, Sensitivity = sens, Specificity = spec,
                            Precision = prec, F1 = f1))
}

plot_cm <- function(cm, title, name) {
  d <- as.data.frame(cm)
  p <- ggplot(d, aes(x = Actual, y = Predicted, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 6) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = title) +
    theme_minimal()
  save_plot(p, name)
}

log_model <- multinom(class ~ age + sex + localization, data = train_bal, trace = FALSE)
summary(log_model)
log_prob <- predict(log_model, newdata = test_data, type = "probs")
log_pred <- ifelse(log_prob > 0.5, "Malignant", "Benign")
log_res <- get_metrics(log_pred, test_data$class)
cat("\nLogistic Regression\n")
print(log_res$cm)
print(round(log_res$metrics, 4))
plot_cm(log_res$cm, "Confusion Matrix - Logistic Regression", "fig8_cm_logistic.png")

x_train <- model.matrix(~ age + sex + localization, data = train_bal)[, -1]
x_test <- model.matrix(~ age + sex + localization, data = test_data)[, -1]
colnames(x_train) <- make.names(colnames(x_train))
colnames(x_test) <- make.names(colnames(x_test))

train_nn <- data.frame(x_train, Malignant = as.numeric(train_bal$class == "Malignant"))
nn_formula <- as.formula(paste("Malignant ~", paste(colnames(x_train), collapse = " + ")))

set.seed(123)
nn_model <- neuralnet(
  nn_formula,
  data = train_nn,
  hidden = 5,
  linear.output = FALSE,
  threshold = 0.05,
  stepmax = 1e6
)

nn_prob <- compute(nn_model, as.data.frame(x_test))$net.result[, 1]
nn_pred <- ifelse(nn_prob > 0.5, "Malignant", "Benign")
nn_res <- get_metrics(nn_pred, test_data$class)
cat("\nMulti-Layer Perceptron\n")
print(nn_res$cm)
print(round(nn_res$metrics, 4))
plot_cm(nn_res$cm, "Confusion Matrix - MLP", "fig9_cm_mlp.png")

plot(nn_model, rep = "best")
dev.copy(png, filename = file.path(out_dir, "fig10_neural_network.png"), width = 1000, height = 700)
dev.off()

nb_model <- naiveBayes(class ~ age + sex + localization, data = train_bal)
nb_pred <- predict(nb_model, newdata = test_data, type = "class")
nb_res <- get_metrics(nb_pred, test_data$class)
cat("\nNaive Bayes\n")
print(nb_res$cm)
print(round(nb_res$metrics, 4))
plot_cm(nb_res$cm, "Confusion Matrix - Naive Bayes", "fig11_cm_naive_bayes.png")

results <- rbind(
  "Logistic Regression" = log_res$metrics,
  "MLP" = nn_res$metrics,
  "Naive Bayes" = nb_res$metrics
)
results <- round(results, 4)
print(results)
write.csv(results, file.path(out_dir, "model_comparison.csv"))

res_long <- data.frame(
  Model = rep(rownames(results), times = ncol(results)),
  Metric = rep(colnames(results), each = nrow(results)),
  Value = as.vector(results)
)
p12 <- ggplot(res_long, aes(x = Metric, y = Value, fill = Model)) +
  geom_bar(stat = "identity", position = "dodge") +
  ylim(0, 1) +
  labs(title = "Model Comparison", x = "Metric", y = "Score") +
  theme_minimal()
save_plot(p12, "fig12_model_comparison.png")

cat("\nAll outputs saved in:", out_dir, "\n")