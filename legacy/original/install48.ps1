# Optional Windows bootstrap. Use from a clean extraction with R 4.5.1, Rtools45,
# locfit 1.5-9.12, statmod 1.5.1 and lattice 0.22-7 installed.
$ErrorActionPreference='Stop'
$root=(Get-Location).Path
$build=Join-Path $env:TEMP ("panel48_"+[guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory "$build/lib" | Out-Null
New-Item -ItemType Directory "$root/lib" -Force | Out-Null
$old=$env:R_LIBS
Push-Location $build
try {
 $env:R_LIBS="$build/lib"
 foreach($line in (Get-Content "$root/revisions.txt")){
  $pkg,$rev=$line.Split(" ")
  if($pkg -notin @("limma","edgeR") -or $rev -notmatch "^[a-f0-9]{40}$"){throw 'Unexpected package revision'}
  if(Test-Path "$root/lib/$pkg"){throw "Use clean extraction for $pkg"}
  curl.exe -fsSL --retry 2 "https://codeload.github.com/bioc/$pkg/tar.gz/$rev" -o "$pkg.tar.gz"
  if($LASTEXITCODE -ne 0){throw 'Download failure'}
  tar -xzf "$pkg.tar.gz"
  if($LASTEXITCODE -ne 0){throw 'Unpack failure'}
  Rscript -e "install.packages('$pkg-$rev',repos=NULL,lib='lib',type='source')"
  Copy-Item -Recurse "lib/$pkg" "$root/lib"
 }
 Rscript -e "library(edgeR);stopifnot(packageVersion('edgeR')=='4.4.1',packageVersion('limma')=='3.62.1')"
 if($LASTEXITCODE -ne 0){throw 'Check installation'}
}finally{Pop-Location; $env:R_LIBS=$old}
