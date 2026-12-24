# Compare `available_memory` with the operating system's own tools (#188)
# Run after `R CMD check`, which leaves the package in "check/EGAnet.Rcheck"
library_path <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(dir.exists(file.path(library_path, "EGAnet")))
.libPaths(c(library_path, .libPaths()))

numbers <- function(text) as.numeric(gsub("[^0-9]", "", text))

# Available and total memory in bytes, independent of the package
reference <- switch(
  Sys.info()[["sysname"]],
  "Linux" = {
    meminfo <- readLines("/proc/meminfo")
    value <- function(key) numbers(grep(paste0("^", key, ":"), meminfo, value = TRUE)) * 1024
    c(available = value("MemAvailable"), total = value("MemTotal"))
  },
  "Darwin" = {
    vm_stat <- system2("vm_stat", stdout = TRUE)
    value <- function(key) numbers(grep(paste0("^Pages ", key, ":"), vm_stat, value = TRUE))
    page_size <- numbers(system2("sysctl", c("-n", "hw.pagesize"), stdout = TRUE))
    c(
      # `vm_stat` lists speculative pages separately from free pages
      available = (value("free") + value("speculative") + value("inactive")) * page_size,
      total = numbers(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE))
    )
  },
  "Windows" = {
    query <- function(property) numbers(system2(
      "powershell",
      c("-NoProfile", "-Command", shQuote(paste0("(Get-CimInstance Win32_OperatingSystem).", property))),
      stdout = TRUE
    )) * 1024
    c(available = query("FreePhysicalMemory"), total = query("TotalVisibleMemorySize"))
  }
)

bytes <- EGAnet:::available_memory()
cat(
  "System:              ", Sys.info()[["sysname"]], "\n",
  "Locale:              ", Sys.getlocale("LC_CTYPE"), "\n",
  "available_memory():  ", round(bytes / 1e+09, 2), " GB\n",
  "Operating system:    ", round(reference[["available"]] / 1e+09, 2), " GB of ",
  round(reference[["total"]] / 1e+09, 2), " GB\n", sep = ""
)

# Memory use changes between the two readings, so allow 10% of the total
stopifnot(
  length(reference) == 2, all(is.finite(reference)),
  length(bytes) == 1, is.finite(bytes),
  abs(bytes - reference[["available"]]) < 0.10 * reference[["total"]]
)
