#include <math.h>
#include <string.h>
#include "vsd_diag.h"

/* z rows of the power-invariant VSD matrix (phase order A B C X Y Z) */
static const float TZ1[6] = {0.5773502692f, -0.2886751346f, -0.2886751346f, -0.5f, 0.0f, 0.5f};
static const float TZ2[6] = {0.0f, 0.5f, -0.5f, 0.2886751346f, -0.5773502692f, 0.2886751346f};
/* analytical switch directions (rad), order AU AL BU BL CU CL XU XL YU YL ZU ZL */
static const float DIR[12] = {3.1415926536f, 0.0f, -1.0471975512f, 2.0943951024f, 1.0471975512f, -2.0943951024f,
                              -0.5235987756f, 2.6179938780f, 1.5707963268f, -1.5707963268f, -2.6179938780f, 0.5235987756f};
static const char *NAMES[13] = {"H", "AU", "AL", "BU", "BL", "CU", "CL", "XU", "XL", "YU", "YL", "ZU", "ZL"};
const char *vd_name(int k) { return (k >= 0 && k <= 12) ? NAMES[k] : "?"; }

static int nearest(float re, float im, float *resid)
{
    float a = atan2f(im, re), best = 10.0f; int k = 0;
    for (int j = 0; j < 12; j++) {
        float d = a - DIR[j];
        while (d > 3.1415926536f) d -= 6.2831853072f;
        while (d < -3.1415926536f) d += 6.2831853072f;
        d = fabsf(d);
        if (d < best) { best = d; k = j; }
    }
    if (resid) *resid = best;
    return k + 1;
}

void vd_init(vd_state *s, float gamma, float Rs, float Lz, float Vdc, float m_fast, float r_thr_deg, float m_thr)
{
    memset(s, 0, sizeof(*s));
    s->fs = 20000.0f; s->gamma = gamma; s->Rs = Rs; s->Lz = Lz; s->Vdc = Vdc; s->m_fast = m_fast;
    s->p_pairs = 4.0f; s->r_thr_rad = r_thr_deg * 0.0174532925f; s->m_thr = m_thr; s->W_fast = 50;
    s->switch_C = s->switch_V = -1; s->n_alarm_sample = -1;
}

static void add_window_sample(vd_state *s, float zr, float zi, float ur, float ui)
{
    if (s->n_in == 0) { s->z0_re = zr; s->z0_im = zi; }
    s->sz_re += zr; s->sz_im += zi; s->su_re += ur; s->su_im += ui; s->n_in++;
    float W = (float)s->n_in;
    if (!s->fast_done && s->n_in == s->W_fast) {
        float T = W / s->fs;
        s->vf_re = s->Rs * s->sz_re / W + s->Lz * (zr - s->z0_re) / T - s->su_re / W;
        s->vf_im = s->Rs * s->sz_im / W + s->Lz * (zi - s->z0_im) / T - s->su_im / W;
        s->fast_done = 1;
        if (hypotf(s->vf_re, s->vf_im) >= s->m_fast * s->Vdc) {          /* gated fast decision */
            s->vV_re = s->vf_re; s->vV_im = s->vf_im;
            s->switch_V = nearest(s->vV_re, s->vV_im, &s->resid_V);
        }
    }
    if (s->n_in == s->Nsync) {                                          /* one electrical period */
        float T = W / s->fs;
        s->vC_re = s->sz_re / W; s->vC_im = s->sz_im / W;
        s->switch_C = nearest(s->vC_re, s->vC_im, 0);
        float pr = s->Rs * s->sz_re / W + s->Lz * (zr - s->z0_re) / T - s->su_re / W;   /* one-period vector */
        float pi = s->Rs * s->sz_im / W + s->Lz * (zi - s->z0_im) / T - s->su_im / W;
        float rp; int kp = nearest(pr, pi, &rp);
        if (s->switch_V < 0) { s->vV_re = pr; s->vV_im = pi; s->switch_V = kp; s->resid_V = rp; }
        /* plausibility on the one-period vector (paper, section 3): residual and magnitude */
        s->plausible = (rp <= s->r_thr_rad) && (hypotf(pr, pi) >= s->m_thr) && (kp == s->switch_V);
        s->decided = 1;
    }
}

int vd_step(vd_state *s, const float iph[6], float uz1, float uz2, float wm)
{
    float zr = 0, zi = 0;
    for (int j = 0; j < 6; j++) { zr += TZ1[j] * iph[j]; zi += TZ2[j] * iph[j]; }
    int was = s->decided;
    if (!s->alarm) {
        /* running RMS over NW samples */
        float e = zr * zr + zi * zi;
        if (s->e2n == VD_NW) s->e2sum -= s->e2[s->e2i]; else s->e2n++;
        s->e2[s->e2i] = e; s->e2sum += e; s->e2i = (s->e2i + 1) % VD_NW;
        s->hz_re[s->hi] = zr; s->hz_im[s->hi] = zi; s->hu_re[s->hi] = uz1; s->hu_im[s->hi] = uz2;
        s->hi = (s->hi + 1) % VD_NP;
        float J = (s->e2n == VD_NW) ? sqrtf(fmaxf(s->e2sum, 0.0f) / VD_NW) : 0.0f;
        s->run = (J > s->gamma) ? s->run + 1 : 0;
        if (s->run >= VD_NP) {
            s->alarm = 1; s->n_alarm_sample = (int)(s->n - (VD_NP - 1));
            float we = s->p_pairs * fabsf(wm);
            s->Nsync = (int)lroundf(s->fs * 6.2831853072f / fmaxf(we, 1.0f));
            if (s->Nsync > VD_NMAX) s->Nsync = VD_NMAX;
            for (int j = 0; j < VD_NP; j++) {          /* replay the buffered samples from the first crossing */
                int q = (s->hi + j) % VD_NP;
                add_window_sample(s, s->hz_re[q], s->hz_im[q], s->hu_re[q], s->hu_im[q]);
            }
        }
    } else if (!s->decided) {
        add_window_sample(s, zr, zi, uz1, uz2);
    }
    s->n++;
    return (!was && s->decided) || (s->fast_done && s->switch_V > 0 && s->n_in == s->W_fast);
}
