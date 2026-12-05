# Convert superassp's addf8.nsp (16-bit PCM) to WAV for MATLAB. Prints the output path.
nsp <- system.file("samples", "sentences", "addf8.nsp", package = "superassp", mustWork = TRUE)
out <- file.path(tempdir(check = TRUE), "..", "cvp_addf8.wav")
invisible(av::av_audio_convert(nsp, out, verbose = FALSE))
cat(normalizePath(out))
