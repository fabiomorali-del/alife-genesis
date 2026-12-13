#!/usr/bin/env python3
"""Render de alta qualidade do universo Genesis -> PNGs + MP4.

Usa pygame com driver SDL "dummy" (headless): escalonamento suave do campo,
linhas com alpha, particulas com halo e HUD com fonte de verdade.

    python3 genesis_render.py --steps 3000 --frame-every 20 --out out_universo
    python3 genesis_render.py --load genomas/g.json --steps 2000 --size 1000
"""
import argparse
import math
import os
import subprocess
import time

import numpy as np

os.environ.setdefault("SDL_VIDEODRIVER", "dummy")
os.environ.setdefault("SDL_AUDIODRIVER", "dummy")

import pygame

import genesis_v1 as G

SPEC_COL = [
    ( 70, 120, 220),   # solvente
    (255, 200,  60),   # lipidio
    (255,  80, 190),   # catalisador
    ( 70, 240, 140),   # MonA
    (255, 120,  50),   # MonB
    (255, 255, 255),   # sensor
]
SPEC_RAD = [2, 2, 3, 2, 2, 4]


def heat_lut():
    """Paleta do campo: quase-preto -> violeta profundo -> azul -> ciano."""
    t = np.linspace(0.0, 1.0, 256)
    r = np.clip(1.6 * t - 0.55, 0, 1) ** 1.4
    g = np.clip(2.0 * t - 1.15, 0, 1)
    b = np.clip(2.6 * t, 0, 1) * 0.95
    return (np.stack([r, g, b], axis=1) * 255).astype(np.uint8)


class Renderer:
    def __init__(self, size: int, panel: int = 300):
        pygame.init()
        pygame.display.set_caption("genesis render")
        self.size = size
        self.panel = panel
        self.surf = pygame.Surface((size, size))
        self.canvas = pygame.Surface((size, size))
        self.out = pygame.Surface((size + panel, size))
        self.lut = heat_lut()
        self.big = pygame.font.SysFont("dejavusansmono", 15, bold=True)
        self.font = pygame.font.SysFont("dejavusansmono", 12)
        self.glow = self._make_glow()

    @staticmethod
    def _make_glow() -> pygame.Surface:
        """Sprite de brilho radial reutilizado para todas as particulas."""
        n = 24
        s = pygame.Surface((n, n), pygame.SRCALPHA)
        c = (n - 1) / 2.0
        for y in range(n):
            for x in range(n):
                d = math.hypot(x - c, y - c) / c
                if d <= 1.0:
                    a = int(200 * (1.0 - d) ** 2.2)
                    s.set_at((x, y), (255, 255, 255, a))
        return s

    def _field(self, u) -> None:
        """Campo de sinal: upsample suave + paleta + mistura com o fundo."""
        c = u.cfg
        ch = u.G[0::c.C].reshape(c.H, c.W).astype(np.float32)
        hi = float(np.percentile(ch, 99.0))
        if hi <= 1e-9:
            hi = 1.0
        img = np.clip(ch / hi, 0.0, 1.0)
        rgb = self.lut[(img * 255).astype(np.intp)]
        small = pygame.surfarray.make_surface(np.transpose(rgb, (1, 0, 2)))
        smooth = pygame.transform.smoothscale(small, (self.size, self.size))
        self.surf.fill((6, 8, 14))
        smooth.set_alpha(150)
        self.surf.blit(smooth, (0, 0))

    def _bonds(self, u) -> None:
        """Ligacoes: cor por idade (nova = verde-quente, velha = azul-frio).
        Cada ligacao e' desenhada quebrada na borda toroidal (minimum image),
        senao uma ligacao entre x=0.99 e x=0.01 vira uma linha de lado a lado."""
        bi, bj, ages = u.active_bonds()
        if bi.size == 0:
            return
        c = u.cfg
        s = self.size / c.L
        amax = max(1e-9, float(ages.max()))
        layer = pygame.Surface((self.size, self.size), pygame.SRCALPHA)
        L = c.L
        half = 0.5 * L
        for a, b, ag in zip(bi.tolist(), bj.tolist(), ages.tolist()):
            t = min(1.0, ag / amax)
            col = (int(110 + 130 * (1 - t)), int(250 - 80 * t),
                   int(160 + 80 * t), 210)
            xa = u.x[a] * s
            dx = u.x[b] - u.x[a]
            if dx[0] > half:
                dx[0] -= L
            elif dx[0] < -half:
                dx[0] += L
            if dx[1] > half:
                dx[1] -= L
            elif dx[1] < -half:
                dx[1] += L
            xb = xa + dx * s
            pygame.draw.line(layer, col, (xa[0], xa[1]), (xb[0], xb[1]), 2)
            # replica a linha nas bordas opostas quando ela sai do quadro
            if xb[0] < 0 or xb[0] > self.size or xb[1] < 0 or xb[1] > self.size:
                for ox in (-self.size, 0, self.size):
                    for oy in (-self.size, 0, self.size):
                        if ox == 0 and oy == 0:
                            continue
                        p0 = (xa[0] + ox, xa[1] + oy)
                        p1 = (xb[0] + ox, xb[1] + oy)
                        if (0 <= p0[0] <= self.size or 0 <= p1[0] <= self.size) and \
                           (0 <= p0[1] <= self.size or 0 <= p1[1] <= self.size):
                            pygame.draw.line(layer, col, p0, p1, 2)
        self.surf.blit(layer, (0, 0))

    def _particles(self, u) -> None:
        c = u.cfg
        s = self.size / c.L
        pts = u.x * s
        bright = 0.55 + 0.45 * np.clip(u.e, 0, 1)
        sp = u.sp
        for i in range(sp.shape[0]):
            k = int(sp[i])
            r = SPEC_RAD[k]
            x, y = int(pts[i, 0]), int(pts[i, 1])
            # halo
            g = self.glow
            gs = r * 2
            if gs > 0:
                gl = pygame.transform.smoothscale(g, (gs * 3, gs * 3))
                gl.set_alpha(int(70 * bright[i]))
                self.surf.blit(gl, (x - gs * 3 // 2, y - gs * 3 // 2),
                               special_flags=pygame.BLEND_ADD)
            col = tuple(int(v * bright[i]) for v in SPEC_COL[k])
            pygame.draw.circle(self.surf, col, (x, y), r)

    def _hud(self, r: dict, u) -> None:
        """Painel lateral: diagnostico, telemetria, leis e legenda."""
        w, h = self.out.get_size()
        self.out.fill((10, 12, 18))
        self.out.blit(self.surf, (0, 0))
        pygame.draw.line(self.out, (40, 46, 60), (self.size, 0),
                         (self.size, h), 1)
        x0 = self.size + 14
        xv = self.size + self.panel - 14
        y = 10
        fh = self.font.get_linesize() + 2

        def line(text, col=(200, 210, 225), f=None, x=None):
            nonlocal y
            f = f or self.font
            self.out.blit(f.render(text, True, col), (x if x is not None else x0, y))
            y += f.get_linesize() + 1

        def rule():
            nonlocal y
            pygame.draw.line(self.out, (38, 44, 58), (x0, y + 2), (xv, y + 2), 1)
            y += 7

        diag = r.get("diagnosis", "")
        dcol = (110, 255, 160) if "BORDA" in diag else (
            (255, 110, 110) if "MORTO" in diag else (
                (255, 195, 90) if "CAOTICO" in diag else (160, 210, 255)))
        line("GENESIS v1", (255, 255, 255), self.big)
        line(f"passo {r.get('step',0)}   t={r.get('time',0)}", (140, 150, 170))
        rule()
        for chunk in _wrap(diag, 30):
            line(chunk, dcol, self.big)
        line(f"Phi = {r.get('fitness_cosmos',0):.3f}", (255, 240, 150), self.big)
        rule()
        rows = [
            ("ligacoes", f"{r.get('bonds',0):>5d}"),
            ("maior macromol.", f"{r.get('largest_component',0):>5d}"),
            ("componentes", f"{r.get('components',0):>5d}"),
            ("vida med. ligacao", f"{r.get('mean_bond_age',0):>5.2f}"),
            ("aglomeracao cv", f"{r.get('clustering_cv',0):>5.2f}"),
            ("entropia H_norm", f"{r.get('shannon_norm',0):>5.3f}"),
            ("complex. LZ", f"{r.get('lz_ratio',0):>5.3f}"),
            ("MI sinal-mov", f"{r.get('mutual_info_bits',0):>5.4f}"),
            ("fora do equil.", f"{r.get('noneq_ratio',0):>5.2f}"),
        ]
        for k, v in rows:
            self.out.blit(self.font.render(k, True, (145, 158, 178)), (x0, y))
            s = self.font.render(v, True, (238, 242, 250))
            self.out.blit(s, (xv - s.get_width(), y))
            y += fh
        rule()
        ld = r.get("laws_digest", {})
        line("LEIS (Theta)", (255, 255, 255), self.big)
        for k, v in (("T_banho", f"{ld.get('T_bath',0):.4f}"),
                     ("gamma", f"{ld.get('gamma',0):.2f}"),
                     ("E_ativ", f"{ld.get('Eact_mean',0):.4f}"),
                     ("k_mola", f"{ld.get('kbond_mean',0):.0f}"),
                     ("A_assim", f"{ld.get('A_asym',0):.4f}")):
            self.out.blit(self.font.render(k, True, (145, 158, 178)), (x0, y))
            s = self.font.render(v, True, (215, 225, 240))
            self.out.blit(s, (xv - s.get_width(), y))
            y += fh
        # legenda ancorada no rodape
        yy = h - len(SPEC_COL) * 18 - 10
        pygame.draw.line(self.out, (38, 44, 58), (x0, yy - 8), (xv, yy - 8), 1)
        for k in range(len(SPEC_COL)):
            pygame.draw.circle(self.out, SPEC_COL[k], (x0 + 6, yy + 7), 5)
            self.out.blit(self.font.render(G.SPECIES_NAMES[k], True,
                                           (195, 205, 220)), (x0 + 20, yy))
            yy += 18

    def frame(self, u, rep: dict) -> pygame.Surface:
        self._field(u)
        self._bonds(u)
        self._particles(u)
        self._hud(rep, u)
        return self.out


def _wrap(text: str, n: int) -> list[str]:
    words, out, cur = text.split(), [], ""
    for wd in words:
        if len(cur) + len(wd) + 1 <= n:
            cur = f"{cur} {wd}".strip()
        else:
            out.append(cur)
            cur = wd
    if cur:
        out.append(cur)
    return out or [""]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--frame-every", type=int, default=20)
    ap.add_argument("--size", type=int, default=800)
    ap.add_argument("--out", type=str, default="out_universo")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--load", type=str, default=None)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    cfg = G.CosmologyConfig.load(args.load) if args.load else G.CosmologyConfig()
    cfg.seed = args.seed
    tel = G.TelemetryEngine(cfg)
    u = G.Universe(cfg)
    rend = Renderer(args.size)
    os.makedirs(args.out, exist_ok=True)

    t0 = time.perf_counter()
    u.step()
    rend.frame(u, tel.measure(u))
    print(f"[render] JIT + 1 frame: {time.perf_counter()-t0:.2f}s")

    n = 0
    rep = tel.measure(u)
    while u.step_idx < args.steps:
        u.step()
        if u.step_idx % args.frame_every == 0:
            if u.step_idx % (args.frame_every * 10) == 0:
                rep = tel.measure(u)
                print(f"[{u.step_idx:6d}] lig={rep['bonds']:4d} "
                      f"maior={rep['largest_component']:3d} cv={rep['clustering_cv']:.2f} "
                      f"phi={rep['fitness_cosmos']:.3f} {rep['diagnosis']}")
            pygame.image.save(rend.frame(u, rep), os.path.join(args.out, f"f{n:05d}.png"))
            n += 1
    pygame.quit()
    print(f"[render] {n} frames em {args.out}")

    ff = os.path.expanduser("~/.hermes/tools/ffmpeg-9.0.1-linux-x64/bin/ffmpeg")
    mp4 = os.path.join(args.out, "universo.mp4")
    r = subprocess.run([ff, "-y", "-framerate", str(args.fps),
                        "-i", os.path.join(args.out, "f%05d.png"),
                        "-c:v", "libx264", "-pix_fmt", "yuv420p",
                        "-crf", "20", mp4], capture_output=True, text=True)
    print(f"[render] mp4: {mp4} (rc={r.returncode})")
    if r.returncode != 0:
        print(r.stderr[-1200:])


if __name__ == "__main__":
    main()
