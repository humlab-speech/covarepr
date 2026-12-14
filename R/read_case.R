# Read one array bundle (manifest.json + gzipped little-endian float64 files) written by fx_save.m
.read_case <- function(dir) {
  man <- jsonlite::fromJSON(file.path(dir, "manifest.json"))
  read <- function(file, n) {
    con <- gzfile(file.path(dir, paste0(file, ".gz")), "rb")
    on.exit(close(con))
    readBin(con, "double", n, size = 8, endian = "little")
  }
  out <- lapply(stats::setNames(names(man$fields), names(man$fields)), function(name) {
    f <- man$fields[[name]]
    if (f$type == "char") return(as.character(f$value))
    size <- as.integer(f$size)
    n <- prod(size)
    v <- if (f$type == "complex") {
      complex(real = read(paste0(name, ".re.bin"), n), imaginary = read(paste0(name, ".im.bin"), n))
    } else read(paste0(name, ".bin"), n)
    if (length(size) > 2 || !any(size == 1)) {
      if (n > 0 || all(size != 1)) dim(v) <- size
    }
    v
  })
  # Old fixtures have no meta: treat them as the core tier.
  attr(out, "meta") <- if (is.null(man$meta)) list() else man$meta
  out
}
