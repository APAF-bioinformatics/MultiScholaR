'use strict';
// KIT-382: the one function the application's page gets from the shell. It opens the system's file or folder dialog and
// returns the chosen path, or null. Nothing else is exposed: no ipcRenderer, no channel name, no other function.
const { contextBridge, ipcRenderer } = require('electron');

contextBridge.exposeInMainWorld('msrShell', {
  choosePath: (request) => ipcRenderer.invoke('msr-choose-path', request),
});
