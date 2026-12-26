/* 300W 半桥 LLC + L6699 行为模型：软启动、稳压、负载阶跃、输出短路。
 * 电路与 LLC_300W_Fault_Startup_Tran.cir 相同，另加 STBY burst 门限；磁件不饱和，不是厂家模型。
 * 编译：gcc -O2 -o llc_sim llc_l6699_sim.c -lm
 * 运行：llc_sim [参数=值 ...]，例如 llc_sim vbus=420 ro=76.8；scan=32 表示在一个开关周期内扫 32 个短路时刻
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double vbus = 390, ro = 7.68, tsc = 16e-3, rsc = 20e-3, tstop = 16.2e-3, dt = 2e-9, scan = 1;
static double lr = 58e-6, cr = 44e-9, lm = 290e-6, n = 33.0 / 8, rtank = 0.08, ron = 0.1, cnode = 598e-12, td = 300e-9;
static double rsr = 14e-3, ce = 940e-6, esr = 15e-3, cc = 20e-6;
static double cf = 220e-12, rfmin = 21.5e3, rfmax = 8.66e3, rss = 10e3, css = 0.47e-6;
static double kis = 0.8 / 4.2, cdly = 1e-6, rdly = 100e3;
static double rup = 68e3, rlo = 3.74e3, rz = 4.7e3, cz = 47e-9, c3 = 2.2e-9, r3 = 1.5e3;
static double rled = 14.7e3, rbias = 1.2e3, ctr = 0.5, burst = 1;
static const double ck = 30e-12; /* 阴极寄生电容，只为避免代数环；太大会让 TL431 局部振荡 */

static const struct { const char *name; double *p; } P[] = {
    {"vbus", &vbus}, {"ro", &ro}, {"tsc", &tsc}, {"rsc", &rsc}, {"tstop", &tstop}, {"dt", &dt}, {"scan", &scan},
    {"lr", &lr}, {"cr", &cr}, {"lm", &lm}, {"esr", &esr}, {"ce", &ce}, {"cf", &cf}, {"rfmin", &rfmin},
    {"rfmax", &rfmax}, {"rss", &rss}, {"css", &css}, {"cdly", &cdly}, {"rdly", &rdly}, {"rled", &rled},
    {"rbias", &rbias}, {"ctr", &ctr}, {"burst", &burst}, {"kis", &kis}};

typedef struct {
    double ipk_start, vo_pk, t90, dly_start, vo_ss, f_ss, ir_ss, vo_pp; /* 短路或阶跃之前 */
    double ipk, vcr_max, vcr_min, vo_min, vo_max, t_stop;              /* 之后 */
    int n_burst, n_stop, n_ocp;
} Result;

static Result run(double t_event)
{
    Result r = {0};
    double hb = 0, il = 0, im = 0, vc = vbus / 2, ve = 0, vo = 0;
    double x = 0, vk = 0, v_cz = 0, v_c3 = 0, vopc = 2, vcss = 0, iled = 0, vled = 0, isen = 0, dly = 0, ph = 0.25;
    double t5 = -1, t50 = -1, sum_vo = 0, sum_f = 0, vmin_ss = 1e9, vmax_ss = 0;
    const double copto = 10e-9 * ctr / 1.5;
    long cnt = 0;
    int olp = 0, o2 = 0, stop = 0, idle = 0, rect = 0, over = 0;
    r.t90 = r.t_stop = -1;
    r.vcr_min = r.vo_min = 1e9;

    for (double t = 0; t < tstop; t += dt) {
        const int after = t >= t_event;
        /* 振荡器与驱动 */
        double f = (2 / rfmin + (2 - vopc) / rfmax + (2 - vcss) / rss) / (6 * cf);
        if (burst > 0.5) {
            if (!idle && vopc < 1.26) { idle = 1; r.n_burst++; }
            if (idle && vopc > 1.29) idle = 0;
        }
        const int off = stop || idle;
        if (!off) ph += f * dt;
        const double fr = ph - floor(ph);
        const int gh = !off && fr > td * f && fr < 0.5, gl = !off && fr > 0.5 + td * f;

        /* 半桥中点：两管都关时由谐振电流给结电容充放电，体二极管钳位 */
        if (gh) hb = vbus - il * ron;
        else if (gl) hb = -il * ron;
        else {
            hb -= il * dt / cnode;
            if (hb > vbus + 0.8) hb = vbus + 0.8;
            if (hb < -0.8) hb = -0.8;
        }

        /* 谐振腔与同步整流（按二极管方向导通） */
        const double vx = hb - vc - il * rtank;
        double isec = rect ? n * fabs(il - im) : 0, vm;
        if (rect) {
            vm = rect * n * (vo + 0.02 + rsr * isec);
            il += (vx - vm) / lr * dt;
            im += vm / lm * dt;
            if ((il - im) * rect <= 0) { im = il; rect = 0; }
        } else {
            vm = vx * lm / (lm + lr);
            il += vx / (lm + lr) * dt;
            im = il;
            if (fabs(vm) > n * (vo + 0.02)) rect = vm > 0 ? 1 : -1;
        }
        vc += il / cr * dt;

        /* 输出：电解 + ESR、陶瓷、负载、短路或阶跃支路 */
        const double ice = (vo - ve) / esr;
        ve += ice / ce * dt;
        vo += (isec - ice - vo / ro - (after ? vo / rsc : 0)) / cc * dt;
        if (vo < 0) vo = 0;

        /* TL431 + 光耦，12V 支路供电 */
        const double aux = vo < 12 ? vo : 12;
        const double vref = (vo / rup + (vo - v_c3) / r3 + (vk - v_cz) / rz - 2e-6) / (1 / rup + 1 / r3 + 1 / rz + 1 / rlo);
        v_c3 += (vo - vref - v_c3) / r3 / c3 * dt;
        v_cz += (vk - vref - v_cz) / rz / cz * dt;
        x += ((vref - 2.495) * 0.2 - x / 1e3) / 32e-9 * dt;
        const double e = x / 0.1 > 60 ? 60 : x / 0.1;
        const double ik = (0.4e-3 + 1e-3 * log1p(exp(e))) * tanh(vk / 0.5);
        for (int j = 0; j < 3; j++) { /* 牛顿法求 LED 压降 */
            iled = 4.4e-13 * expm1(vled / 0.0517);
            const double dv = ((aux - vk - vled) / rled - iled) / (1 / rled + (iled + 4.4e-13) / 0.0517);
            vled += dv > 0.1 ? 0.1 : dv;
        }
        vk += (iled + (aux - vk) / rbias - (vk - vref - v_cz) / rz - ik) / ck * dt;
        vopc += ((2 - vopc) / rfmax - ctr * iled * tanh(vopc / 0.2) - vopc / 200e3) / copto * dt;

        /* ISEN 两级与 DELAY */
        isen += (kis * il - isen) / 150e-9 * dt;
        if (isen > 0.8) { t5 = t + 5e-6; t50 = t + 50e-6; if (!over && !after) r.n_ocp++; }
        over = isen > 0.8;
        if (dly > 2) olp = 1;
        if (isen > 1.5) o2 = 1;
        if (dly > 3.5) { olp = 0; o2 = 0; stop = 1; }
        if (o2) stop = 1;
        if (stop && dly < 0.3 && !o2) { stop = 0; ph = 0.25; }
        dly += (((t < t50 || olp || o2) ? 350e-6 : 0) - dly / rdly) / cdly * dt;
        const int dis = t < t5 || olp || stop;
        vcss += ((2 - vcss) / rss - (dis ? vcss / 120 : 0)) / css * dt;

        /* 统计 */
        const double a = fabs(il);
        if (!after) {
            if (a > r.ipk_start) r.ipk_start = a;
            if (vo > r.vo_pk) r.vo_pk = vo;
            if (dly > r.dly_start) r.dly_start = dly;
            if (r.t90 < 0 && vo > 43.2) r.t90 = t;
            if (t > t_event - 0.4e-3) {
                sum_vo += vo; sum_f += f; cnt++;
                if (a > r.ir_ss) r.ir_ss = a;
                if (vo < vmin_ss) vmin_ss = vo;
                if (vo > vmax_ss) vmax_ss = vo;
            }
        } else {
            if (a > r.ipk) r.ipk = a;
            if (vc > r.vcr_max) r.vcr_max = vc;
            if (vc < r.vcr_min) r.vcr_min = vc;
            if (vo < r.vo_min) r.vo_min = vo;
            if (vo > r.vo_max) r.vo_max = vo;
            if (stop && r.t_stop < 0) { r.t_stop = t - t_event; r.n_stop++; }
        }
    }
    if (cnt) { r.vo_ss = sum_vo / cnt; r.f_ss = sum_f / cnt; r.vo_pp = vmax_ss - vmin_ss; }
    return r;
}

int main(int argc, char **argv)
{
    for (int i = 1; i < argc; i++) {
        char *eq = strchr(argv[i], '=');
        int ok = 0;
        for (size_t j = 0; eq && j < sizeof P / sizeof *P; j++)
            if (strlen(P[j].name) == (size_t)(eq - argv[i]) && !strncmp(P[j].name, argv[i], eq - argv[i])) {
                *P[j].p = atof(eq + 1);
                ok = 1;
            }
        if (!ok) { fprintf(stderr, "unknown argument: %s\n", argv[i]); return 1; }
    }
    double lo = 1e9, hi = 0, vh = 0, vl = 1e9, th = 0;
    for (int k = 0; k < (int)scan; k++) {
        const Result r = run(tsc + k * 10.49e-6 / scan);
        if (k == 0) {
            printf("start: Ipk %.2f A  t90 %.2f ms  Vo_pk %.2f V  OCP1 %d  DELAY %.2f V  burst %d\n",
                   r.ipk_start, r.t90 * 1e3, r.vo_pk, r.n_ocp, r.dly_start, r.n_burst);
            printf("steady: Vo %.2f V  pp %.0f mV  f %.1f kHz  Ir_pk %.2f A\n", r.vo_ss, r.vo_pp * 1e3, r.f_ss / 1e3, r.ir_ss);
            printf("after: Ipk %.2f A  Vcr %.0f/%.0f V  Vo %.2f..%.2f V  stop %.1f us\n",
                   r.ipk, r.vcr_max, r.vcr_min, r.vo_min, r.vo_max, r.t_stop * 1e6);
        }
        if (r.ipk < lo) lo = r.ipk;
        if (r.ipk > hi) hi = r.ipk;
        if (r.vcr_max > vh) vh = r.vcr_max;
        if (r.vcr_min < vl) vl = r.vcr_min;
        if (r.t_stop > th) th = r.t_stop;
    }
    if (scan > 1) printf("scan %d: Ipk %.2f..%.2f A  Vcr %.0f/%.0f V  stop <= %.1f us\n", (int)scan, lo, hi, vh, vl, th * 1e6);
    return 0;
}
