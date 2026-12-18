suppressMessages({library(terra); library(ruska, lib.loc = "/home/claude/rlib_dev")})
source("/home/claude/ruska/inst/scripts/bridge/modis_bridge.R")
args <- commandArgs(TRUE); site <- args[1]; cdir <- args[2]; mf <- args[3]
cube <- file.path("/home/claude/testdata/ls", site, "ruska", cdir)
t0 <- Sys.time()
bt <- bridge_table(cube, mf, min_cover = 0.8)
saveRDS(bt, paste0("bt_", site, ".rds"))
cat(site, ":", nrow(bt), "cell-scenes,", length(unique(bt$scene)), "scenes,", length(unique(bt$mcell)), "MODIS cells;",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
print(table(bt$sensor, cut(bt$year, c(1999, 2005, 2012, 2016, 2021, 2026))))
