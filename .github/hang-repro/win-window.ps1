# ShowWindow on the MultiScholaR main window: 6 minimise, 0 hide, 9 restore, 5 show. -Handle 0 finds the window
# (the Electron browser process's MainWindowHandle); the handle is printed first so a hidden window can be found again.
param([int]$Show, [long]$Handle = 0)
Add-Type -Name W -Namespace U -MemberDefinition @'
[DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int c);
[DllImport("user32.dll")] public static extern bool IsIconic(IntPtr h);
[DllImport("user32.dll")] public static extern bool IsWindowVisible(IntPtr h);
'@
$h = [IntPtr]$Handle
if ($h -eq [IntPtr]::Zero) {
    $h = (Get-Process MultiScholaR -ErrorAction SilentlyContinue | Where-Object { $_.MainWindowHandle -ne [IntPtr]::Zero } | Select-Object -First 1).MainWindowHandle
}
if (-not $h -or $h -eq [IntPtr]::Zero) { Write-Output "0 no-window"; exit 0 }
$r = [U.W]::ShowWindow($h, $Show)
Start-Sleep -Milliseconds 500
Write-Output "$($h.ToInt64()) previous-visible=$r iconic=$([U.W]::IsIconic($h)) visible=$([U.W]::IsWindowVisible($h))"
