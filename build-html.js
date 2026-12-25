// writes SangerWeb.html: the whole app in one file, no installation needed
const fs=require('fs');
let h=fs.readFileSync(__dirname+'/index.html','utf8');
for(const f of ['core.js','ui.js']) h=h.replace(`<script src="${f}"></script>`,()=>`<script>\n${fs.readFileSync(__dirname+'/'+f,'utf8')}</script>`);
fs.writeFileSync(__dirname+'/SangerWeb.html',h);
