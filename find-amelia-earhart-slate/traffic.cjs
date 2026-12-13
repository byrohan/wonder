// Summarize historical presence tiles for the R377 test. No identification.
// Global Fishing Watch https://globalfishingwatch.org/ CC BY-NC 4.0.
// https://creativecommons.org/licenses/by-nc/4.0/
'use strict';
const fs=require('node:fs');
const crypto=require('node:crypto');
const path=require('node:path');
const {execFileSync}=require('node:child_process');
const Lerc=require('lerc');
const root=process.env.TRAFFIC_CACHE || 'sources/traffic';
const base='https://tiledimageservices7.arcgis.com/rUSNqhFNeFnLs98e/arcgis/rest/services/';
const catalog={};
const rows=['layer,utc,row,col,valid,positive,nearestCoreNM,nearTarawa,sha256'];
const wait=ms=>new Promise(resolve=>setTimeout(resolve,ms));
async function read(type,tail,name) {
    const url=base+(type.endsWith('matched')?'sar_detection_yearly_'+type:'vessel_presence_hours_'+type)+'_v02/ImageServer'+tail;
    const file=path.join(root,name);
    if(!fs.existsSync(file)){
        await wait(750);
        const buf=execFileSync('curl',['-fsSL','--max-filesize','1500000','--max-time','45','--retry','1',url],{maxBuffer:1500000});
        fs.writeFileSync(file,buf);
    }
    return fs.readFileSync(file);
}
async function tile(type,day,row=34,col=1){
    if(!catalog[type]){
        const meta=JSON.parse(await read(type,'?f=json',type+'.json'));
        const info=meta.tileInfo;
        if(info.origin.x!==-180 || info.origin.y!==90 || info.spatialReference.wkid!==4326 ||
           info.lods[7].resolution!==0.01 || info.cols!==256 || info.rows!==256)throw Error('grid changed');
        const dates=JSON.parse(await read(type,'/slices?f=json',type+'slices.json')).slices;
        catalog[type]=new Map(dates.map(s=>{
            const v=s.multidimensionalDefinition[0].values[0];
            return [new Date(Array.isArray(v)?v[0]:v).toISOString().slice(0,10),s.sliceId];
        }));
    }
    const id=catalog[type].get(day);
    if(id===undefined)throw Error(day);
    const prefix=type.endsWith('matched')?type+day.slice(0,4):type[0]+day;
    const data=await read(type,'/tile/7/'+row+'/'+col+'?sliceId='+id,prefix+'-'+row+'-'+col+'.lerc');
    const {width,height,mask,pixels}=Lerc.decode(data.buffer.slice(data.byteOffset,data.byteOffset+data.byteLength));
    if(width!==256||height!==256||pixels.length!==1)throw Error('unexpected tile');
    const hash=crypto.createHash('sha256').update(data).digest('hex');
    let valid=0,positive=0,nearest=Infinity,tarawa=0;
    for(let i=0;i<65536;i++){
        if(mask && !mask[i])continue;
        valid++;
        if(!(pixels[0][i]>0))continue;
        positive++;
        const lon=-180+(256*col+i%256+.5)*.01;
        const lat=90-(256*row+Math.floor(i/256)+.5)*.01;
        if(col===137)tarawa+=Number(Math.hypot(lon-172.95,lat-1.385)<.06);
        else nearest=Math.min(nearest,60*Math.hypot(lon+176.317375,lat-1.295876));
    }
    rows.push([type,day,row,col,valid,positive,isFinite(nearest)?nearest.toFixed(3):'',tarawa,hash].join(','));
    return {valid,positive,tarawa,nearest};
}
async function main(){
    fs.mkdirSync(root,{recursive:true});
    await Lerc.load();
    const port=await tile('monthly','2023-11-01',34,137);
    if(port.tarawa<1)throw Error('check eastern port control');
    console.log('control',port);
    const all=[];
    for(let yr=2020;yr<=2025;yr++){
        for(let mo=1;mo<=12;mo++){
            const day=yr+'-'+String(mo).padStart(2,'0')+'-01';
            all.push(await tile('monthly',day));
        }
    }
    console.log('months with positive cells, cell-months, minimum NM',all.filter(x=>x.positive).length,
        all.reduce((a,b)=>a+b.positive,0),Math.min(...all.map(x=>x.nearest)));
    for(const day of ['2023-11-14','2023-11-19','2024-10-24','2024-10-29']){
        const row=day.endsWith('29')?35:34;
        console.log(day,await tile('daily',day,row));
        if(row===35)console.log('southern month',await tile('monthly','2024-10-01',35));
    }
    for(const season of ['2023-01-01','2024-01-01'])
        for(const type of ['matched','unmatched'])
            for(const row of [34,35])console.log(season,type,row,await tile(type,season,row));
    fs.writeFileSync(process.argv[2]||path.join(root,'traffic.csv'),rows.join('\n')+'\n');
}
main().catch(e=>{console.error(e);process.exitCode=1});
