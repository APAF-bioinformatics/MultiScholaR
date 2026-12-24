param([string]$Group)
$here = $PSScriptRoot
function Go($mode, $tag, $route, $more = @{}) {
  "=============== $mode $tag $route"
  $env:UX_MODE = $mode; $env:UX_TAG = $tag; foreach ($k in $more.Keys) { Set-Item "Env:$k" $more[$k] }
  node "$here\audit.js" $route; "ended with $LASTEXITCODE"
  foreach ($k in $more.Keys) { Remove-Item "Env:$k" }
}
switch ($Group) {
  'w-special' { Go integration int integration; Go stop stop limpa }
  'w-integration' { Go integration int integration }
  'w-install' { Go route local dia; Go route first lfq @{UX_SHORT = '1' }; Go reopen reopen lfq; $env:UX_MINUTES = '30'; node "$here\install.js" w13 }
}
exit 0
