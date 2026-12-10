# ShowWindow on the MultiScholaR main window: 6 minimise, 0 hide, 9 restore, 5 show. -Handle 0 finds the window; the
# handle is printed first on the last line so a hidden window can be found again.
# Rerun 3: Get-Process's MainWindowHandle was 0 for the Electron browser process (rerun 2), so the window is found with
# EnumWindows: the top-level windows of the process listening on the debugging port (9222), or of any process named
# MultiScholaR / MULTIS~n (long or 8.3 short path), preferring a titled Chrome_WidgetWin_1 window.
param([int]$Show, [long]$Handle = 0)
Add-Type -Name W -Namespace U -MemberDefinition @'
[DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int c);
[DllImport("user32.dll")] public static extern bool IsIconic(IntPtr h);
[DllImport("user32.dll")] public static extern bool IsWindowVisible(IntPtr h);
[DllImport("user32.dll")] public static extern IntPtr GetWindow(IntPtr h, uint cmd);
[DllImport("user32.dll")] public static extern uint GetWindowThreadProcessId(IntPtr h, out uint pid);
[DllImport("user32.dll", CharSet = CharSet.Unicode)] public static extern int GetWindowText(IntPtr h, System.Text.StringBuilder s, int n);
[DllImport("user32.dll", CharSet = CharSet.Unicode)] public static extern int GetClassName(IntPtr h, System.Text.StringBuilder s, int n);
public delegate bool EnumProc(IntPtr h, IntPtr l);
[DllImport("user32.dll")] public static extern bool EnumWindows(EnumProc f, IntPtr l);
public static System.Collections.Generic.List<IntPtr> All() {
    var list = new System.Collections.Generic.List<IntPtr>();
    EnumWindows((h, l) => { list.Add(h); return true; }, IntPtr.Zero);
    return list;
}
'@
$h = [IntPtr]$Handle
if ($h -eq [IntPtr]::Zero) {
    $pids = @()
    $owner = (Get-NetTCPConnection -LocalPort 9222 -State Listen -ErrorAction SilentlyContinue | Select-Object -First 1).OwningProcess
    if ($owner) { $pids += [uint32]$owner }
    $pids += @(Get-Process -ErrorAction SilentlyContinue | Where-Object { $_.ProcessName -match '^(MultiScholaR|MULTIS~\d)$' } | ForEach-Object { [uint32]$_.Id })
    $pids = @($pids | Select-Object -Unique)
    $candidates = @(foreach ($w in [U.W]::All()) {
        [uint32]$p = 0; [void][U.W]::GetWindowThreadProcessId($w, [ref]$p)
        if ($pids -contains $p -and [U.W]::GetWindow($w, 4) -eq [IntPtr]::Zero) {
            $t = New-Object System.Text.StringBuilder 256; [void][U.W]::GetWindowText($w, $t, 256)
            $c = New-Object System.Text.StringBuilder 256; [void][U.W]::GetClassName($w, $c, 256)
            [pscustomobject]@{ Handle = $w; Pid = $p; Title = $t.ToString(); Class = $c.ToString(); Visible = [U.W]::IsWindowVisible($w) }
        }
    })
    Write-Output "pids $($pids -join ','); windows: $(($candidates | ForEach-Object { "$($_.Handle.ToInt64()) $($_.Pid) [$($_.Class)] '$($_.Title)' visible=$($_.Visible)" }) -join ' ; ')"
    $pick = $candidates | Where-Object { $_.Class -eq 'Chrome_WidgetWin_1' -and $_.Title -like '*MultiScholaR*' } | Select-Object -First 1
    if (-not $pick) { $pick = $candidates | Where-Object { $_.Class -eq 'Chrome_WidgetWin_1' -and $_.Visible } | Select-Object -First 1 }
    if ($pick) { $h = $pick.Handle }
}
if ($h -eq [IntPtr]::Zero) { Write-Output "0 no-window"; exit 0 }
$r = [U.W]::ShowWindow($h, $Show)
Start-Sleep -Milliseconds 500
Write-Output "$($h.ToInt64()) previous-visible=$r iconic=$([U.W]::IsIconic($h)) visible=$([U.W]::IsWindowVisible($h))"
