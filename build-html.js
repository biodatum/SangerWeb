// writes SangerWeb.html: the whole app in one file, no installation needed
const fs=require('fs');
let h=fs.readFileSync(__dirname+'/index.html','utf8');
for(const f of ['core.js','ui.js']) h=h.replace(`<script src="${f}"></script>`,()=>`<script>\n${fs.readFileSync(__dirname+'/'+f,'utf8')}</script>`);
// fonts and icon are embedded so that the single file needs nothing beside it
h=h.replace(/url\((fonts\/[^)]+)\)/g,(_,f)=>`url(data:font/woff2;base64,${fs.readFileSync(__dirname+'/'+f,'base64')})`);
h=h.replace('href="favicon.svg"',()=>`href="data:image/svg+xml;base64,${fs.readFileSync(__dirname+'/favicon.svg','base64')}"`);
fs.writeFileSync(__dirname+'/SangerWeb.html',h);
