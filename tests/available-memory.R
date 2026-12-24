# Available memory (#188)
library(EGAnet)

# Always a single value, whatever the operating system or language
bytes <- EGAnet:::available_memory()
print(bytes)
stopifnot(is.double(bytes), length(bytes) == 1)

# Known (and plausible) on the major operating systems
if(Sys.info()[["sysname"]] %in% c("Windows", "Darwin", "Linux")){
  stopifnot(is.finite(bytes), bytes > 1e+06, bytes < 1e+15)
}

# Cannot be more than the memory of the machine
if(file.exists("/proc/meminfo")){
  total <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
  stopifnot(bytes <= as.numeric(gsub("[^0-9]", "", total)) * 1024)
}

# Parallelization runs and restores the user's option
options(future.globals.maxSize = 12345678)
results <- EGAnet:::parallel_process(
  iterations = 2, FUN = function(){1}, ncores = 1, progress = FALSE
)
stopifnot(
  identical(results, list(1, 1)),
  getOption("future.globals.maxSize") == 12345678
)
