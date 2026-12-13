#!/usr/bin/env python3
"""HUD ao vivo do Genesis via HTTP (para o portal do Maestri).

Roda o universo numa thread e serve:
    /         -> pagina com canvas + HUD (auto-atualiza)
    /state    -> JSON com particulas, ligacoes, campo e telemetria

    python3 genesis_hud.py --port 8777 --seed 3
"""
import argparse
import base64
import json
import math
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

import genesis_v1 as G

STATE: dict = {}
LOCK = threading.Lock()
CONFIG = {"running": True, "speed": 1}


def sim_loop(cfg, target_hz=30):
    tel = G.TelemetryEngine(cfg)
    u = G.Universe(cfg)
    u.step()                      # aquece JIT
    rep = tel.measure(u)
    last_measured = u.step_idx
    MEASURE_EVERY = 30
    while True:
        t0 = time.perf_counter()
        if CONFIG["running"]:
            n = max(1, CONFIG["speed"])
            for _ in range(n):
                u.step()
            # mede por distancia percorrida, nao por modulo: o passo avanca
            # em saltos de `speed`, entao step_idx % 30 quase nunca da zero
            if u.step_idx - last_measured >= MEASURE_EVERY:
                rep = tel.measure(u)
                last_measured = u.step_idx
        c = u.cfg
        bi, bj, ages = u.active_bonds()
        # campo -> uint8 64x64
        ch = u.G[0::c.C].reshape(c.H, c.W)
        hi = float(np.percentile(ch, 98.0)) or 1.0
        fld = np.clip(ch / hi * 255.0, 0, 255).astype(np.uint8)
        # particulas quantizadas em 0..4095 (2 bytes) para payload pequeno
        px = np.clip(u.x[:, 0] / c.L * 4095, 0, 4095).astype(np.uint16)
        py = np.clip(u.x[:, 1] / c.L * 4095, 0, 4095).astype(np.uint16)
        with LOCK:
            STATE.update({
                "step": u.step_idx,
                "report": rep,
                "W": c.W, "H": c.H,
                "field": base64.b64encode(fld.tobytes()).decode(),
                "x": base64.b64encode(px.tobytes()).decode(),
                "y": base64.b64encode(py.tobytes()).decode(),
                "sp": base64.b64encode(u.sp.astype(np.uint8).tobytes()).decode(),
                "n": int(u.sp.shape[0]),
                "bonds": base64.b64encode(bi.astype(np.uint16).tobytes()).decode(),
                "bonds2": base64.b64encode(bj.astype(np.uint16).tobytes()).decode(),
                "nb": int(bi.size),
            })
        dt = time.perf_counter() - t0
        time.sleep(max(0.0, 1.0 / target_hz - dt))


PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>GENESIS v1</title>
<style>
 html,body{margin:0;background:#080a10;color:#dfe6f2;
   font:12px/1.45 ui-monospace,DejaVu Sans Mono,monospace;overflow:hidden}
 #wrap{display:flex;height:100vh}
 #cv{flex:1;min-width:0;display:block;image-rendering:auto}
 #hud{width:296px;padding:12px 14px;box-sizing:border-box;background:#0b0e15;
   border-left:1px solid #232b3a;overflow:hidden}
 h1{font-size:14px;margin:0 0 2px;letter-spacing:.08em;color:#fff}
 .sub{color:#7b869b;margin-bottom:9px}
 hr{border:0;border-top:1px solid #202836;margin:9px 0}
 .diag{font-size:12px;font-weight:700;margin:5px 0}
 .phi{font-size:17px;font-weight:700;color:#ffe58a;margin:4px 0 2px}
 .row{display:flex;justify-content:space-between;gap:10px;padding:1.5px 0}
 .row .k{color:#8b96ab}
 .row .v{color:#eef2fa;font-variant-numeric:tabular-nums}
 .sec{color:#fff;font-weight:700;margin:2px 0 4px;font-size:12px;
   letter-spacing:.05em}
 .lg{display:flex;align-items:center;gap:7px;padding:1px 0}
 .dot{width:9px;height:9px;border-radius:50%;flex:0 0 auto}
</style></head><body><div id="wrap">
<canvas id="cv"></canvas>
<div id="hud">
 <h1>GENESIS v1</h1>
 <div class="sub" id="sub">passo 0</div>
 <div class="diag" id="diag"></div>
 <div class="phi" id="phi">Phi = 0.000</div>
 <hr>
 <div id="rows"></div>
 <hr>
 <div class="sec">LEIS (Theta)</div>
 <div id="laws"></div>
 <hr>
 <div class="sec">ESPECIES</div>
 <div id="leg"></div>
</div></div>
<script>
const SPEC=[[70,120,220],[255,200,60],[255,80,190],[70,240,140],[255,120,50],[255,255,255]];
const RAD=[2,2.5,3,2.5,2.5,4];
const NAMES=["Solvente","Lipidio","Catalisador","MonA","MonB","Sensor"];
const cv=document.getElementById('cv'), ctx=cv.getContext('2d');
const off=document.createElement('canvas');
function b64(s){const bin=atob(s),a=new Uint8Array(bin.length);
  for(let i=0;i<bin.length;i++)a[i]=bin.charCodeAt(i);return a;}
function fit(){cv.width=cv.clientWidth;cv.height=cv.clientHeight;}
addEventListener('resize',fit);fit();
function lut(){const t=new Float32Array(768);
  for(let i=0;i<256;i++){const u=i/255;
    t[i*3]=255*Math.pow(Math.max(0,1.6*u-0.55),1.4);
    t[i*3+1]=255*Math.max(0,2.0*u-1.15);
    t[i*3+2]=255*Math.max(0,2.6*u)*0.95;}
  return t;}
const LUT=lut();
let last=null;
async function tick(){
  try{
    const s=await (await fetch('/state',{cache:'no-store'})).json();
    last=s; draw(s); hud(s);
  }catch(e){}
  requestAnimationFrame(()=>setTimeout(tick,60));
}
function draw(s){
  const W=cv.width,H=cv.height;
  // campo
  const f=b64(s.field), fw=s.W, fh=s.H;
  off.width=fw;off.height=fh;
  const octx=off.getContext('2d'), img=octx.createImageData(fw,fh);
  for(let i=0;i<fw*fh;i++){const v=f[i]*3;
    img.data[i*4]=LUT[v];img.data[i*4+1]=LUT[v+1];
    img.data[i*4+2]=LUT[v+2];img.data[i*4+3]=255;}
  octx.putImageData(img,0,0);
  ctx.globalAlpha=1;ctx.fillStyle='#05070c';ctx.fillRect(0,0,W,H);
  ctx.globalAlpha=0.72;ctx.imageSmoothingEnabled=true;
  ctx.drawImage(off,0,0,fw,fh,0,0,W,H);ctx.globalAlpha=1;
  // ligacoes
  const bx=b64(s.bonds), by=b64(s.bonds2);
  const X=new Uint16Array(b64(s.x).buffer), Y=new Uint16Array(b64(s.y).buffer);
  const S=b64(s.sp);
  ctx.strokeStyle='rgba(150,255,200,0.55)';ctx.lineWidth=1;
  ctx.beginPath();
  const bv=new Uint16Array(bx.buffer), bw=new Uint16Array(by.buffer);
  for(let i=0;i<s.nb;i++){
    const a=bv[i], b=bw[i];
    ctx.moveTo(X[a]/4095*W, Y[a]/4095*H);
    ctx.lineTo(X[b]/4095*W, Y[b]/4095*H);}
  ctx.stroke();
  // particulas
  for(let i=0;i<s.n;i++){
    const k=S[i];
    ctx.fillStyle='rgb('+SPEC[k][0]+','+SPEC[k][1]+','+SPEC[k][2]+')';
    ctx.beginPath();
    ctx.arc(X[i]/4095*W, Y[i]/4095*H, RAD[k], 0, 6.2832);
    ctx.fill();}
}
function hud(s){
  const r=s.report;
  document.getElementById('sub').textContent='passo '+r.step+'   t='+r.time;
  const d=r.diagnosis||'';
  const el=document.getElementById('diag');
  el.textContent=d;
  el.style.color=d.includes('BORDA')?'#6effa0':d.includes('MORTO')?'#ff7070':
    d.includes('CAOTICO')?'#ffc35a':'#a0d2ff';
  document.getElementById('phi').textContent='Phi = '+(r.fitness_cosmos||0).toFixed(3);
  const rows=[['ligacoes',r.bonds],['maior macromol.',r.largest_component],
    ['componentes',r.components],['vida med. ligacao',(r.mean_bond_age||0).toFixed(2)],
    ['aglomeracao cv',(r.clustering_cv||0).toFixed(2)],
    ['entropia H_norm',(r.shannon_norm||0).toFixed(3)],
    ['complex. LZ',(r.lz_ratio||0).toFixed(3)],
    ['MI sinal-mov',(r.mutual_info_bits||0).toFixed(4)+(r.mutual_info_significant?' (z='+(r.mutual_info_z||0).toFixed(1)+')':' (n.s.)')],
    ['fora do equil.',(r.noneq_ratio||0).toFixed(2)],
    ['energia interna',(r.mean_internal_energy||0).toFixed(3)]];
  document.getElementById('rows').innerHTML=rows.map(
    ([k,v])=>`<div class="row"><span class="k">${k}</span><span class="v">${v}</span></div>`).join('');
  const L=r.laws_digest||{};
  const laws=[['T_banho',L.T_bath],['gamma',L.gamma],['E_ativ',L.Eact_mean],
    ['k_mola',L.kbond_mean],['A_assim',L.A_asym]];
  document.getElementById('laws').innerHTML=laws.map(
    ([k,v])=>`<div class="row"><span class="k">${k}</span><span class="v">${v}</span></div>`).join('');
  document.getElementById('leg').innerHTML=NAMES.map((n,i)=>
    `<div class="lg"><span class="dot" style="background:rgb(${SPEC[i]})"></span>${n}</div>`).join('');
}
tick();
</script></body></html>"""


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):
        pass

    def do_GET(self):
        if self.path.startswith("/state"):
            with LOCK:
                body = json.dumps(STATE).encode()
            ctype = "application/json"
        elif self.path.startswith("/toggle"):
            CONFIG["running"] = not CONFIG["running"]
            body = b'{"ok":true}'
            ctype = "application/json"
        elif self.path.startswith("/faster"):
            CONFIG["speed"] = min(50, CONFIG["speed"] * 2)
            body = json.dumps(CONFIG).encode()
            ctype = "application/json"
        else:
            body = PAGE.encode()
            ctype = "text/html; charset=utf-8"
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8777)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--hz", type=int, default=30)
    ap.add_argument("--steps-per-tick", type=int, default=2)
    args = ap.parse_args()

    CONFIG["speed"] = args.steps_per_tick
    cfg = G.CosmologyConfig()
    cfg.seed = args.seed
    th = threading.Thread(target=sim_loop, args=(cfg, args.hz), daemon=True)
    th.start()
    srv = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    print(f"[genesis-hud] http://127.0.0.1:{args.port}", flush=True)
    srv.serve_forever()


if __name__ == "__main__":
    main()
