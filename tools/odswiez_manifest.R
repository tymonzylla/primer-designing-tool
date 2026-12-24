# Przelicza sumy kontrolne w manifest.json. Posit Connect Cloud wdraża tylko pliki z manifestu,
# a stara suma potrafi zepsuć wdrożenie po cichu, więc uruchom to przed każdym commitem,
# który zmienia pliki aplikacji:  Rscript tools/odswiez_manifest.R
linie <- readLines("manifest.json", warn = FALSE, encoding = "UTF-8")
pliki <- regmatches(paste(linie, collapse = "\n"),
                    gregexpr('"[^"]+": \\{\\s*\n\\s*"checksum"', paste(linie, collapse = "\n")))[[1]]
pliki <- sub('": \\{.*$', "", sub('^"', "", pliki))
brak <- pliki[!file.exists(pliki)]
if (length(brak)) stop("Manifest wymienia pliki, których nie ma: ", paste(brak, collapse = ", "))
sledzone <- system("git ls-files", intern = TRUE)
nieslad <- setdiff(pliki, sledzone)
if (length(nieslad)) stop("Manifest wymienia pliki spoza gita (nie wdrożą się): ",
                          paste(nieslad, collapse = ", "))
for (p in pliki) {
  nowa <- tools::md5sum(p)[[1]]
  wzor <- sprintf('"%s": {', p)
  i <- grep(wzor, linie, fixed = TRUE)
  if (length(i) != 1) stop("Nie umiem znaleźć wpisu dla ", p)
  linie[i + 1] <- sub('"checksum": "[0-9a-f]*"', sprintf('"checksum": "%s"', nowa), linie[i + 1])
}
writeLines(linie, "manifest.json", useBytes = TRUE)
cat("Przeliczono sumy dla", length(pliki), "plików\n")
