/*
Copyright (C) 2026 Sergio Vargas, Biodatum (biodatum.io)
SPDX-License-Identifier: GPL-3.0-or-later
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General
Public License as published by the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. It is distributed WITHOUT ANY WARRANTY. See the file LICENSE.
*/
const {app,BrowserWindow,Menu,dialog}=require('electron');
const path=require('path');
const open=()=>{const win=new BrowserWindow({width:1300,height:800});
  win.webContents.on('will-prevent-unload',e=>{
    if(dialog.showMessageBoxSync(win,{type:'question',buttons:['Cancel','Close without saving'],cancelId:0,message:'There are unsaved changes.'})===1) e.preventDefault();});
  win.loadFile(path.join(__dirname,'index.html'));};
app.whenReady().then(()=>{if(process.platform!=='darwin')Menu.setApplicationMenu(null);open();app.on('activate',()=>{if(!BrowserWindow.getAllWindows().length)open();});});
app.on('window-all-closed',()=>{if(process.platform!=='darwin')app.quit();});
