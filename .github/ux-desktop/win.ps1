# Operating-system actions of the UX audit driver on Windows (test tooling only).
param([Parameter(Mandatory)][string]$Action, [string]$A, [string]$B)
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Windows.Forms, System.Drawing
Add-Type @'
using System; using System.Text; using System.Collections.Generic; using System.Runtime.InteropServices;
public static class W {
  [DllImport("user32.dll")] public static extern bool SetProcessDPIAware();
  public delegate bool EnumProc(IntPtr h, IntPtr l);
  [DllImport("user32.dll")] public static extern bool EnumWindows(EnumProc p, IntPtr l);
  [DllImport("user32.dll")] public static extern bool IsWindowVisible(IntPtr h);
  [DllImport("user32.dll", CharSet=CharSet.Unicode)] public static extern int GetWindowText(IntPtr h, StringBuilder s, int n);
  [DllImport("user32.dll")] public static extern uint GetWindowThreadProcessId(IntPtr h, out uint pid);
  [StructLayout(LayoutKind.Sequential)] public struct RECT { public int L, T, R, B; }
  [DllImport("user32.dll")] public static extern bool GetWindowRect(IntPtr h, out RECT r);
  [DllImport("user32.dll")] public static extern bool PostMessage(IntPtr h, uint m, IntPtr w, IntPtr l);
  [DllImport("user32.dll")] public static extern bool SetForegroundWindow(IntPtr h);
  [DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int c);
  [DllImport("user32.dll")] public static extern bool SetWindowPos(IntPtr h, IntPtr a, int x, int y, int w, int t, uint f);
  [DllImport("user32.dll")] public static extern bool BringWindowToTop(IntPtr h);
  [DllImport("user32.dll")] public static extern bool SetCursorPos(int x, int y);
  [DllImport("user32.dll")] public static extern void mouse_event(uint f, uint x, uint y, uint d, IntPtr e);
  [DllImport("user32.dll")] public static extern void keybd_event(byte vk, byte scan, uint flags, IntPtr e);
  [DllImport("user32.dll", CharSet=CharSet.Unicode)] public static extern IntPtr FindWindow(string c, string t);
  [DllImport("ntdll.dll")] public static extern int NtSuspendProcess(IntPtr h);
  [DllImport("ntdll.dll")] public static extern int NtResumeProcess(IntPtr h);
  [DllImport("ntdll.dll")] public static extern int NtQueryInformationProcess(IntPtr h, int c, ref uint v, int n, IntPtr r);
  [DllImport("ntdll.dll")] public static extern int NtSetInformationProcess(IntPtr h, int c, ref uint v, int n);
  [DllImport("kernel32.dll", SetLastError=true)] public static extern IntPtr CreateRemoteThread(IntPtr h, IntPtr a, UIntPtr s, IntPtr start, IntPtr p, uint f, IntPtr id);
}
'@
[void][W]::SetProcessDPIAware()
switch ($Action) {
  'shot' {
    # not $b: PowerShell names ignore case and $B is a typed string parameter
    $bounds = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds
    $bmp = New-Object System.Drawing.Bitmap $bounds.Width, $bounds.Height
    $g = [System.Drawing.Graphics]::FromImage($bmp); $g.CopyFromScreen($bounds.Location, [System.Drawing.Point]::Empty, $bounds.Size)
    $bmp.Save($A, [System.Drawing.Imaging.ImageFormat]::Png); $g.Dispose(); $bmp.Dispose()
  }
  'windows' {
    $list = [System.Collections.Generic.List[object]]::new()
    [void][W]::EnumWindows({ param($h, $l)
      if ([W]::IsWindowVisible($h)) {
        $s = New-Object System.Text.StringBuilder 512; [void][W]::GetWindowText($h, $s, 512)
        $q = New-Object W+RECT; [void][W]::GetWindowRect($h, [ref]$q)
        if ($s.Length -gt 0 -or (($q.R - $q.L) -gt 400 -and ($q.B - $q.T) -gt 250)) { $p = 0; [void][W]::GetWindowThreadProcessId($h, [ref]$p); $r = New-Object W+RECT; [void][W]::GetWindowRect($h, [ref]$r)
          $list.Add([pscustomobject]@{ id = "$($h.ToInt64())"; pid = $p; title = $s.ToString(); x = $r.L; y = $r.T; w = $r.R - $r.L; h = $r.B - $r.T }) } }
      $true }, [IntPtr]::Zero)
    ConvertTo-Json -Compress -InputObject @($list)
  }
  # the runner's own windows would cover the application
  'clear' { Get-Process | Where-Object { $_.MainWindowHandle -ne 0 -and ($_.MainWindowTitle -match 'hosted-compute-agent|System Properties') } | ForEach-Object { [void][W]::ShowWindow($_.MainWindowHandle, 6) }
    $h = [W]::FindWindow($null, 'System Properties'); if ($h -ne [IntPtr]::Zero) { [void][W]::PostMessage($h, 0x0010, [IntPtr]::Zero, [IntPtr]::Zero) } }
  'focus' { $h = [IntPtr][int64]$A; [W]::keybd_event(0x12, 0, 0, [IntPtr]::Zero); [void][W]::SetForegroundWindow($h); [W]::keybd_event(0x12, 0, 2, [IntPtr]::Zero); [void][W]::BringWindowToTop($h); [System.Windows.Forms.SendKeys]::SendWait('{ESC}') }
  'front' { $h = [IntPtr][int64]$A; [W]::keybd_event(0x12, 0, 0, [IntPtr]::Zero); [void][W]::SetForegroundWindow($h); [W]::keybd_event(0x12, 0, 2, [IntPtr]::Zero) }
  'close' { [void][W]::PostMessage([IntPtr][int64]$A, 0x0010, [IntPtr]::Zero, [IntPtr]::Zero) }
  'alt' { [W]::keybd_event(0x12, 0, 0, [IntPtr]::Zero); Start-Sleep -Milliseconds 80; [W]::keybd_event(0x12, 0, 2, [IntPtr]::Zero) }
  'size' { $wh = $B -split 'x'; [void][W]::SetWindowPos([IntPtr][int64]$A, [IntPtr]::Zero, 40, 40, [int]$wh[0], [int]$wh[1], 0x0014) }
  'keys' { [System.Windows.Forms.SendKeys]::SendWait($A) }
  'rclick' { [void][W]::SetCursorPos([int]$A, [int]$B); [W]::mouse_event(0x0008, 0, 0, 0, [IntPtr]::Zero); [W]::mouse_event(0x0010, 0, 0, 0, [IntPtr]::Zero) }
  'lclick' { [void][W]::SetCursorPos([int]$A, [int]$B); [W]::mouse_event(0x0002, 0, 0, 0, [IntPtr]::Zero); [W]::mouse_event(0x0004, 0, 0, 0, [IntPtr]::Zero) }
  'procs' {
    $root = $A.TrimEnd('\') + '\'
    $list = @(Get-CimInstance Win32_Process | Where-Object { $_.ExecutablePath -and $_.ExecutablePath.StartsWith($root, 'OrdinalIgnoreCase') } |
      ForEach-Object { [pscustomobject]@{ pid = $_.ProcessId; ppid = $_.ParentProcessId; state = ''; name = $_.Name; cmd = "$($_.CommandLine)" } })
    ConvertTo-Json -Compress -InputObject $list
  }
  'suspend' { [void][W]::NtSuspendProcess((Get-Process -Id ([int]$A)).Handle) }
  'resume' { [void][W]::NtResumeProcess((Get-Process -Id ([int]$A)).Handle) }
  # 12 = ProcessDefaultHardErrorMode; bit 2 = no crash report for this program
  'errormode' { $h = (Get-Process -Id ([int]$A)).Handle; [uint32]$v = 0; $q = [W]::NtQueryInformationProcess($h, 12, [ref]$v, 4, [IntPtr]::Zero); $was = $v; $v = [uint32]($v -band 0xFFFFFFFD)
    $s = [W]::NtSetInformationProcess($h, 12, [ref]$v, 4); [uint32]$now = 0; [void][W]::NtQueryInformationProcess($h, 12, [ref]$now, 4, [IntPtr]::Zero); "read $q was $was set $s now $now" }
  # the engine below the starter $A (the program that has loaded R.dll), as 'errormode'
  'dumpable' { $all = @(Get-CimInstance Win32_Process | Select-Object ProcessId, ParentProcessId); $q = @([int]$A); $found = 0
    while ($q.Count -and -not $found) { $q = @($all | Where-Object { $q -contains $_.ParentProcessId } | ForEach-Object { $_.ProcessId }); foreach ($x in $q) { if ((Get-Process -Id $x -ErrorAction SilentlyContinue).Modules.ModuleName -contains 'R.dll') { $found = $x } } }
    if (-not $found) { "none below $A"; break }
    "engine $found " + (& $PSCommandPath errormode "$found") }
  # an access violation in a new thread of a program this driver started (to prove that a dump is made and read)
  'crash' { $h = (Get-Process -Id ([int]$A)).Handle; $t = [W]::CreateRemoteThread($h, [IntPtr]::Zero, [UIntPtr]::Zero, [IntPtr]16, [IntPtr]::Zero, 0, [IntPtr]::Zero); "thread $t error $([Runtime.InteropServices.Marshal]::GetLastWin32Error())" }
  'resolution' { Set-DisplayResolution -Width ([int]$A) -Height ([int]$B) -Force | Out-Null; $bounds = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds; "$($bounds.Width)x$($bounds.Height)" }
  'workarea' { $w = [System.Windows.Forms.Screen]::PrimaryScreen.WorkingArea; "$($w.Width)x$($w.Height)" }
  default { throw "unknown action $Action" }
}
