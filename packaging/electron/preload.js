'use strict';
// KIT-382: the functions the application's page gets from the shell. choosePath opens the system's file or folder dialog
// and returns the chosen path, or null. openResultsFolder (G6-08) takes nothing and returns nothing to act on: the shell
// opens the present project's folder. Nothing else is exposed: no ipcRenderer, no channel name, no other function.
const { contextBridge, ipcRenderer } = require('electron');

contextBridge.exposeInMainWorld('msrShell', {
  choosePath: (request) => ipcRenderer.invoke('msr-choose-path', request),
  openResultsFolder: () => ipcRenderer.invoke('msr-open-results'),
});
