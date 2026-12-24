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
  [DllImport("user32.dll")] public static extern bool BringWindowToTop(IntPtr h);
  [DllImport("user32.dll")] public static extern bool SetCursorPos(int x, int y);
  [DllImport("user32.dll")] public static extern void mouse_event(uint f, uint x, uint y, uint d, IntPtr e);
  [DllImport("user32.dll")] public static extern void keybd_event(byte vk, byte scan, uint flags, IntPtr e);
  [DllImport("ntdll.dll")] public static extern int NtSuspendProcess(IntPtr h);
  [DllImport("ntdll.dll")] public static extern int NtResumeProcess(IntPtr h);
}
'@
[void][W]::SetProcessDPIAware()
switch ($Action) {
  'shot' {
    $b = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds
    $bmp = New-Object System.Drawing.Bitmap $b.Width, $b.Height
    $g = [System.Drawing.Graphics]::FromImage($bmp); $g.CopyFromScreen($b.Location, [System.Drawing.Point]::Empty, $b.Size)
    $bmp.Save($A, [System.Drawing.Imaging.ImageFormat]::Png); $g.Dispose(); $bmp.Dispose()
  }
  'windows' {
    $list = [System.Collections.Generic.List[object]]::new()
    [void][W]::EnumWindows({ param($h, $l)
      if ([W]::IsWindowVisible($h)) {
        $s = New-Object System.Text.StringBuilder 512; [void][W]::GetWindowText($h, $s, 512)
        if ($s.Length -gt 0) { $p = 0; [void][W]::GetWindowThreadProcessId($h, [ref]$p); $r = New-Object W+RECT; [void][W]::GetWindowRect($h, [ref]$r)
          $list.Add([pscustomobject]@{ id = "$($h.ToInt64())"; pid = $p; title = $s.ToString(); x = $r.L; y = $r.T; w = $r.R - $r.L; h = $r.B - $r.T }) } }
      $true }, [IntPtr]::Zero)
    ConvertTo-Json -Compress -InputObject @($list)
  }
  'focus' { $h = [IntPtr][int64]$A; [W]::keybd_event(0x12, 0, 0, [IntPtr]::Zero); [void][W]::SetForegroundWindow($h); [W]::keybd_event(0x12, 0, 2, [IntPtr]::Zero); [void][W]::BringWindowToTop($h); [System.Windows.Forms.SendKeys]::SendWait('{ESC}') }
  'close' { [void][W]::PostMessage([IntPtr][int64]$A, 0x0010, [IntPtr]::Zero, [IntPtr]::Zero) }
  'alt' { [W]::keybd_event(0x12, 0, 0, [IntPtr]::Zero); Start-Sleep -Milliseconds 80; [W]::keybd_event(0x12, 0, 2, [IntPtr]::Zero) }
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
  'resolution' { Set-DisplayResolution -Width ([int]$A) -Height ([int]$B) -Force | Out-Null; $b = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds; "$($b.Width)x$($b.Height)" }
  'workarea' { $w = [System.Windows.Forms.Screen]::PrimaryScreen.WorkingArea; "$($w.Width)x$($w.Height)" }
  default { throw "unknown action $Action" }
}
