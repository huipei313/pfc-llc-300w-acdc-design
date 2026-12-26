"""300W LLC 主变（PQ32/30，33:8:8）绕组交流损耗计算：给出 Rac/Rdc，替换基线里直接取的 1.4。

用法：python llc_xfmr_rac.py
依赖：numpy
方法（来源写在《LLC变压器交流损耗计算.md》）：
  1. 主方法：一维磁场 + 平方场导数（Sullivan 2001）。按时域波形求每层 H(x,t)，再求每股的邻近损耗，
     天然包含谐波、励磁电流和“不导通那半边副边”的涡流。
  2. 交叉核对一：Sullivan 1999 的 litz 闭式（单一绕组段、正弦电流）。
  3. 交叉核对二：Dowell 方程，litz 按 sqrt(股数) 层等效（Tourkhani/Viarouge 的处理方式）。
没有覆盖：气隙边缘磁通、窗口两端的二维漏磁、并联束之间的环流、束内换位不完全、引出线。都会使实际值更大。
"""
import sys
from dataclasses import dataclass, replace

import numpy as np

# ============================== 参数 ==============================
MU0 = 4e-7 * np.pi
T_CU = 100.0                       # 铜温 °C
RHO = 1.724e-8 * (1 + 0.00393 * (T_CU - 20))

NP, NS = 33, 8
VO, IO = 48.0, 6.25
LM = 290e-6
FS = 95.5e3                        # 390V 满载工作频率（计算脚本值）
BW = 18.7e-3                       # 骨架绕线宽度，一维磁场的路径长度
MLT = 67e-3                        # 平均匝长，与 pfc_llc_300w_calc.py 相同
P_CORE = 0.54                      # 磁芯损耗，取自基线
DT_PER_W = 31 / 2.3                # 基线：2.3W 对应约 31K

D_STRAND = 0.1e-3
STR_P, STR_S = 40, 60              # 原边每匝股数；副边每层、每个半绕组每匝股数（两层并联共 120 股）
H_P, H_S = 1.04e-3, 1.03e-3        # 原边层高、副边层高（基线的绕制结构）


@dataclass
class Layer:
    name: str
    kind: str                      # P 或 S
    turns: int
    strands: int                   # 每匝股数（副边为一个半绕组）
    h: float
    share: float = 1.0             # 副边该层承担的电流比例


def stack(d=D_STRAND, share_a=0.5, interleaved=True):
    """由内（中柱）到外的层序。改股径时保持铜面积不变。"""
    k = (D_STRAND / d) ** 2
    p1 = Layer("P1", "P", 17, round(STR_P * k), H_P)
    p2 = Layer("P2", "P", 16, round(STR_P * k), H_P)
    sa = Layer("S1a+S2a", "S", NS, round(STR_S * k), H_S, share_a)
    sb = Layer("S1b+S2b", "S", NS, round(STR_S * k), H_S, 1 - share_a)
    return [p1, sa, sb, p2] if interleaved else [p1, p2, sa, sb]


def waveforms(fs=FS, points=4096, magnetizing=True):
    """fs≈fr 处的满载波形：副边两半交替半正弦，原边 = 反射负载电流 + 三角励磁电流。"""
    th = np.arange(points) / points
    n = NP / NS
    i_pk = IO * np.pi / 2
    s = i_pk * np.sin(2 * np.pi * th)
    im_pk = n * VO / (4 * LM * fs) if magnetizing else 0.0
    im = im_pk * np.where(th < 0.5, 4 * th - 1, 3 - 4 * th)
    return dict(ip=s / n + im, is1=np.maximum(s, 0), is2=np.maximum(-s, 0), net_s=s, fs=fs)


def field_loss(layers, w, d=D_STRAND, bw=BW, gap_inside=True, slices=60):
    """一维磁场法。返回各绕组的直流损耗、邻近损耗，单位 W。"""
    dt = 1 / w["fs"] / len(w["ip"])
    area = np.pi * d ** 2 / 4
    mmf = [l.turns * w["ip"] if l.kind == "P" else -l.turns * l.share * w["net_s"] for l in layers]
    # 气隙在中柱：外侧 H=0，净励磁安匝全部落在最内侧
    outer = list(np.cumsum(mmf[::-1], axis=0)[::-1]) + [np.zeros_like(w["ip"])]
    offset = 0.0 if gap_inside else outer[0]     # 对照：假设内侧 H=0
    r = {"P": [0.0, 0.0], "S": [0.0, 0.0]}
    for i, l in enumerate(layers):
        inner_h, outer_h = (outer[i] - offset) / bw, (outer[i + 1] - offset) / bw
        x = (np.arange(slices) + 0.5) / slices
        h = inner_h[None, :] + x[:, None] * (outer_h - inner_h)[None, :]
        dbdt = MU0 * (np.roll(h, -1, axis=1) - np.roll(h, 1, axis=1)) / (2 * dt)
        halves = 1 if l.kind == "P" else 2
        length = l.turns * MLT * l.strands * halves
        r[l.kind][1] += np.pi * d ** 4 / (64 * RHO) * np.mean(dbdt ** 2) * length
        rdc = RHO * l.turns * MLT / (l.strands * area)
        i2 = np.mean(w["ip"] ** 2) if l.kind == "P" else l.share ** 2 * (np.mean(w["is1"] ** 2) + np.mean(w["is2"] ** 2))
        r[l.kind][0] += rdc * i2
    return r


def skin_factor(d, f):
    """单股趋肤系数的低频展开；d < 2δ 时误差很小。"""
    delta = np.sqrt(RHO / (np.pi * f * MU0))
    return 1 + (d / delta) ** 4 / 768


def result(layers, w, d=D_STRAND, **kw):
    r = field_loss(layers, w, d, **kw)
    fp, fs_ = (1 + r[k][1] / r[k][0] + skin_factor(d, w["fs"]) - 1 for k in "PS")
    pdc = r["P"][0] + r["S"][0]
    pac = r["P"][0] * fp + r["S"][0] * fs_
    return dict(p_dc=r["P"][0], s_dc=r["S"][0], fp=fp, fs=fs_, pdc=pdc, pac=pac, f=pac / pdc)


# ============================== 交叉核对公式 ==============================
def sullivan(n_turn, strands, d, f, bw=BW):
    """Sullivan 1999：Fr = 1 + π²ω²μ0²N²n²d⁶k/(768ρ²bw²)，k=1（绕组段一侧 H=0）。"""
    om = 2 * np.pi * f
    return 1 + np.pi ** 2 * om ** 2 * MU0 ** 2 * n_turn ** 2 * strands ** 2 * d ** 6 / (768 * RHO ** 2 * bw ** 2)


def dowell_litz(n_turn, strands, d, f, bw=BW):
    """Dowell：每匝 litz 等效成 sqrt(n) 层，每层 N*sqrt(n) 股。"""
    delta = np.sqrt(RHO / (np.pi * f * MU0))
    m = np.sqrt(strands)
    h = d * np.sqrt(np.pi / 4)
    xi = h / delta * np.sqrt(n_turn * np.sqrt(strands) * h / bw)
    skin = (np.sinh(2 * xi) + np.sin(2 * xi)) / (np.cosh(2 * xi) - np.cos(2 * xi))
    prox = (np.sinh(xi) - np.sin(xi)) / (np.cosh(xi) + np.cos(xi))
    return xi * (skin + 2 * (m ** 2 - 1) / 3 * prox)


def self_test():
    """正弦电流、无励磁、单一绕组段时，磁场法必须回到 Sullivan 闭式。"""
    w = waveforms(magnetizing=False)
    only = [Layer("P", "P", 17, STR_P, H_P)]
    r = field_loss(only, w)
    a, b = 1 + r["P"][1] / r["P"][0], sullivan(17, STR_P, D_STRAND, FS)
    assert abs((a - 1) / (b - 1) - 1) < 2e-3, (a, b)
    c = dowell_litz(17, STR_P, D_STRAND, FS)
    assert abs((c - 1) / (b - 1) - 1) < 0.10, (c, b)
    ip = waveforms()["ip"]
    assert abs(np.sqrt(np.mean(ip ** 2)) - 1.97) < 0.02, "原边有效值应与基线 1.97A 一致"
    return a, b, c


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    a, b, c = self_test()
    print(f"核对（17T x 40 股，正弦，一侧 H=0）：磁场法 {a:.4f}  Sullivan {b:.4f}  Dowell {c:.4f}")

    w = waveforms()
    base = result(stack(), w)

    def show(name, r):
        tot = r["pac"] + P_CORE
        print(f"  {name:<30}{r['fp']:>7.3f}{r['fs']:>7.3f}{r['f']:>7.3f}{r['pdc']:>7.2f}{r['pac']:>7.2f}{tot:>7.2f}{tot * DT_PER_W:>6.0f}")

    print(f"\n铜温 {T_CU:.0f} °C，{FS / 1e3:.1f} kHz，趋肤深度 {np.sqrt(RHO / (np.pi * FS * MU0)) * 1e3:.3f} mm")
    print(f"  {'工况':<28}{'Fr原':>6}{'Fr副':>6}{'Fr总':>6}{'Pdc':>7}{'Pac':>7}{'加磁芯':>5}{'约K':>5}")
    show("基准：0.1mm，P/S/S/P", base)
    show("若用旧系数 1.4", dict(base, fp=1.4, fs=1.4, f=1.4, pac=1.4 * base["pdc"]))
    print("  -- 股径（铜面积不变）")
    for d in (0.05e-3, 0.071e-3, 0.1e-3, 0.15e-3, 0.2e-3):
        show(f"{d * 1e3:.3g}mm，原 {stack(d)[0].strands} 股", result(stack(d), w, d))
    print("  -- 层数与交错")
    show("不交错 P/P/S/S", result(stack(interleaved=False), w))
    for d in (0.2e-3,):
        show("不交错 + 0.2mm", result(stack(d, interleaved=False), w, d))
    print("  -- 并联副边分流（a 层比例）")
    for sa in (0.6, 0.7):
        show(f"a:b = {sa * 100:.0f}:{(1 - sa) * 100:.0f}", result(stack(share_a=sa), w))
    print("  -- 频率")
    for f in (77.4e3, 110.8e3, 130e3):
        show(f"{f / 1e3:.1f} kHz", result(stack(), waveforms(f)))
    print("  -- 模型假设")
    show("不计励磁电流", result(stack(), waveforms(magnetizing=False)))
    show("内侧 H=0（气隙不在中柱）", result(stack(), w, gap_inside=False))
    show("磁场宽度取绕组宽 16.5mm", result(stack(), w, bw=16.5e-3))
    return 0


if __name__ == "__main__":
    sys.exit(main())
