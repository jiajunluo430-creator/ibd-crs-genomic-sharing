import fs from 'node:fs/promises';
import path from 'node:path';
import { createRequire } from 'node:module';
const requireBundle=createRequire(import.meta.url);
const { Workbook, SpreadsheetFile }=await import(requireBundle('node:url').pathToFileURL(requireBundle.resolve('@oai/artifact-tool')).href);
const [inputs,output]=process.argv.slice(2);
const tabs=JSON.parse(await fs.readFile(inputs,'utf8'));
const wb=Workbook.create();
function col(i){let s='';for(i++;i;i=Math.floor((i-1)/26))s=String.fromCharCode(65+(i-1)%26)+s;return s;}
for(const [j,d] of tabs.entries()){
 const sh=wb.worksheets.add(d.name);sh.showGridLines=false;
 const k=d.heads.length,end=col(k-1),last=4+d.rows.length,range=s=>sh.getRange(s);
 const cap=col(Math.min(k-1,7)); range('A1:'+cap+'1').merge();range('A2:'+cap+'2').merge();
 range('A1').values=[[d.name]];range('A2').values=[[d.desc]];
 range('A1:'+end+'1').format.fill='#294e66';range('A1:'+cap+'1').format.font={name:'Arial',size:14,color:'#ffffff',bold:true};range('A1:'+end+'1').format.rowHeight=25;
 range('A2:'+end+'2').format.fill='#e5f1ee';range('A2:'+cap+'2').format.wrapText=true;range('A2:'+end+'2').format.rowHeight=34;
 range('A4:'+end+'4').values=[d.heads];
 for(let n=0;n<d.rows.length;n+=400){let z=d.rows.slice(n,n+400).map(row=>row.map(x=>x===null?'NA':x));range('A'+(5+n)+':'+end+(4+n+z.length)).values=z;}
 if(d.rows.length){const tbl=sh.tables.add('A4:'+end+last,true,'SuppTable'+(j+1));tbl.style='TableStyleMedium2';}
 range('A4:'+end+'4').format.fill='#246760';range('A4:'+end+'4').format.font={name:'Arial',color:'#ffffff',bold:true,size:10};range('A4:'+end+'4').format.rowHeight=33;range('A4:'+end+'4').format.wrapText=true;
 for(let i=0;i<k;i++){let sample=d.rows.slice(0,125).map(r=>typeof r[i]==='string'?r[i].length:0).sort((a,b)=>a-b);
 const width=j===0?[49,100,14][i]:Math.min(58,Math.max(13,Math.min(34,d.heads[i].length*1.09),sample[Math.floor(sample.length*.85)]||0));range(col(i)+'1:'+col(i)+'2').format.columnWidth=width;}
 sh.freezePanes.freezeRows(4);
 if(j===0){range('A5:C'+last).format.wrapText=true;range('A5:C'+last).format.rowHeight=34;}
}
await (await SpreadsheetFile.exportXlsx(wb)).save(output);
console.log('Exported '+tabs.length+' worksheets.');
