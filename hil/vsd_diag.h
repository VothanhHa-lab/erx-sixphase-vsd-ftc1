/* vsd_diag.h - training-free open-switch locator in the z plane (real-time implementation).
 * Runs once per control sample (fs = 20 kHz). Single precision, no dynamic memory, O(1) per sample.
 * Inputs per sample: six phase currents (A), commanded z voltages after allocation (V), mechanical speed (rad/s).
 * Detection: J = RMS of |i_z| over NW samples; alarm after NP consecutive samples with J > gamma.
 * Window starts at the first sample of the persistent crossing (kept in a ring buffer).
 * Decisions: C = mean i_z over one electrical period; V = Rs*mean(i_z) + Lz*(i_z,end - i_z,start)/W - mean(u_z*)
 * over 2.5 ms if |V|/Vdc >= m_fast, otherwise over one period.  Nearest of the 12 analytical directions.
 */
#ifndef VSD_DIAG_H
#define VSD_DIAG_H
#include <stdint.h>

#define VD_NW 20          /* RMS window, 1 ms at 20 kHz          */
#define VD_NP 10          /* persistence, samples                */
#define VD_NMAX 1600      /* longest window (300 rpm period = 1000) */

typedef struct {
    /* parameters */
    float fs, gamma, Rs, Lz, Vdc, m_fast, p_pairs, r_thr_rad, m_thr;
    int   W_fast;                       /* 2.5 ms -> 50 samples */
    /* detection state */
    float e2[VD_NW]; float e2sum; int e2i, e2n;
    int run;
    float hz_re[VD_NP], hz_im[VD_NP], hu_re[VD_NP], hu_im[VD_NP]; int hi;   /* ring buffer of the last NP samples */
    /* window state */
    int alarm, n_in, Nsync;
    float z0_re, z0_im, sz_re, sz_im, su_re, su_im;
    float vf_re, vf_im; int fast_done;
    /* outputs */
    int decided, switch_C, switch_V, plausible, n_alarm_sample;
    float vC_re, vC_im, vV_re, vV_im, resid_V;
    long n;
} vd_state;

void vd_init(vd_state *s, float gamma, float Rs, float Lz, float Vdc, float m_fast, float r_thr_deg, float m_thr);
/* returns 1 at the sample where a decision becomes available */
int vd_step(vd_state *s, const float iph[6], float uz1, float uz2, float wm);
const char *vd_name(int k);
#endif
