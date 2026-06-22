
sub_df <- read.csv("/Users/mingsmacbook/Desktop/20260604Test/cache/subcomplex_heatmap_data.csv", stringsAsFactors = FALSE)
saveRDS(sub_df, file = "/Users/mingsmacbook/Desktop/20260604Test/cache/subcomplex_heatmap_data.rds")
cat("Saved: subcomplex_heatmap_data.rds (", nrow(sub_df), "rows)
")

heat_df <- read.csv("/Users/mingsmacbook/Desktop/20260604Test/cache/cbs_pancancer_matrix.csv", stringsAsFactors = FALSE, row.names = 1)
saveRDS(heat_df, file = "/Users/mingsmacbook/Desktop/20260604Test/cache/cbs_pancancer_matrix.rds")
cat("Saved: cbs_pancancer_matrix.rds (", nrow(heat_df), "rows)
")
