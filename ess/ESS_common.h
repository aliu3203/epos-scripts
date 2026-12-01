// ESS_common.h -- event and track selection shared by V2Const.C (pass 1) and ESS.C (pass 2), so that both
// passes of the event-shape-selection analysis (Xu et al., arXiv:2307.14997) see exactly the same events.
//
//   POI          : pi+/- only (EPOS id +-120, AVFD 2101/-1899), final state, 0.2 < pT < 2 GeV/c, |y| < 1  (paper Sec. III)
//   q2,B particles: charged pi/K/p and pbar (EPOS +-120, +-130, +-1120; AVFD UrQMD codes), 0.2 < pT < 2, 1 < |y| < 2
//                  (paper App. A; used only for q2,B)
//   events       : bMin < b < bMax, the production window of the sample (30-40%: 8.4-9.2 fm, 70-80%: 12.5-13.4 fm),
//                  at least 2 pi+ and 2 pi- among the POI
//   Psi_RP       : the "phi" branch = angle of the impact parameter (true reaction plane; EPOS4 root-file structure doc).
//                  Not psi2 (participant plane) or phir (event plane w.r.t. the impact parameter).
//   AVFD input   : read the same way (see MakeChain); psi = 0, no impact-parameter cut (all events are 30-40%).
//                  The reference macro also mirrors py in every second event; that leaves every cosine and |Q| here
//                  unchanged, and its a1 is taken from the unmirrored angles, so it is not done.
#ifndef ESS_COMMON_H
#define ESS_COMMON_H

#include <cmath>
#include <cstdlib>
#include <vector>
#include "TChain.h"
#include "TFile.h"
#include "TLeaf.h"

namespace ess {

const double ptMin = 0.2, ptMax = 2.0;
const double yPOI = 1.0;                 // POI:   |y| < 1
const double yBlo = 1.0, yBhi = 2.0;     // q2,B:  1 < |y| < 2
static double bMin = 8.4, bMax = 9.2;    // impact-parameter window, set from the macros' bmin/bmax arguments
const double M_PI_CH = 0.13957, M_K_CH = 0.493677, M_PROTON = 0.938272;

struct Event {
    double cpsi, spsi;                   // cos/sin(Psi_RP)
    std::vector<double> px, py, c, s;    // POI momentum and cos/sin(phi)
    std::vector<int> q;                  // POI charge
    int Np, Nm;                          // number of pi+ / pi-
    double QBx, QBy; int NB;             // q2,B sub-event: Sum cos2phi, Sum sin2phi, multiplicity
};

// Input format, decided from the first file: EPOS (tree "teposevent") or AVFD (tree "tr", the input of the authors'
// Parity_EPD_pbp.C: UrQMD particle codes, reaction plane along x (psi = 0), only 30-40% events, Imp not filled).
static bool avfd = false;

inline TChain* MakeChain(const char* filepat){
    TChain probe("teposevent");
    probe.Add(filepat);
    TFile* f = probe.GetListOfFiles()->GetEntries() ? TFile::Open(probe.GetListOfFiles()->At(0)->GetTitle()) : 0;
    avfd = f && f->Get("tr") && !f->Get("teposevent");
    delete f;
    TChain* ch = new TChain(avfd ? "tr" : "teposevent");
    ch->Add(filepat);
    ch->SetBranchStatus("*", 0);
    const char* eposb[] = {"np","bim","phi","px","py","pz","id","ist"};
    const char* avfdb[] = {"Mult","Px","Py","Pz","PID"};
    if(avfd) for(const char* b : avfdb) ch->SetBranchStatus(b, 1);
    else     for(const char* b : eposb) ch->SetBranchStatus(b, 1);
    return ch;
}

// species (0 pi, 1 K, 2 p) and charge of a particle code; false if it is not a charged pi/K/p
inline bool Species(int id, int& sp, int& q){
    if(avfd){                                                         // ID_pip ... ID_pb of Parity_EPD_pbp.C
        switch(id){
            case 2101: sp = 0; q = +1; return true;   case -1899: sp = 0; q = -1; return true;
            case 1106: sp = 1; q = +1; return true;   case -1106: sp = 1; q = -1; return true;
            case 1001: sp = 2; q = +1; return true;   case -1001: sp = 2; q = -1; return true;
        }
        return false;
    }
    int aid = std::abs(id);                                           // EPOS codes
    sp = (aid == 120) ? 0 : (aid == 130) ? 1 : (aid == 1120) ? 2 : -1;
    q = (id > 0) ? 1 : -1;
    return sp >= 0;
}

inline double Rapidity(double m, double px, double py, double pz){
    double E = std::sqrt(m*m + px*px + py*py + pz*pz);
    return 0.5*std::log((E+pz)/(E-pz));
}

// Read entry i; returns false if the event fails the selection.
inline bool ReadEvent(TChain* ch, Long64_t i, Event& ev){
    ch->GetEntry(i);
    double psi = 0;                                                   // AVFD: psi = 0, every event 30-40%
    if(!avfd){
        double bim = ch->GetLeaf("bim")->GetValue(0);
        if(bim < bMin || bim > bMax) return false;
        psi = ch->GetLeaf("phi")->GetValue(0);
    }
    ev.cpsi = std::cos(psi); ev.spsi = std::sin(psi);
    ev.px.clear(); ev.py.clear(); ev.c.clear(); ev.s.clear(); ev.q.clear();
    ev.Np = ev.Nm = 0; ev.QBx = ev.QBy = 0; ev.NB = 0;

    int np = (int)ch->GetLeaf(avfd ? "Mult" : "np")->GetValue(0);
    TLeaf *lpx = ch->GetLeaf(avfd ? "Px" : "px"), *lpy = ch->GetLeaf(avfd ? "Py" : "py"), *lpz = ch->GetLeaf(avfd ? "Pz" : "pz");
    TLeaf *lid = ch->GetLeaf(avfd ? "PID" : "id"), *lst = avfd ? 0 : ch->GetLeaf("ist");
    for(int t = 0; t < np; t++){
        if(lst && (int)lst->GetValue(t) != 0) continue;              // EPOS: final state only (AVFD output is final)
        int sp, id = (int)lid->GetValue(t), qq;
        if(!Species(id, sp, qq)) continue;                            // not a charged pi/K/p
        double m = (sp == 0) ? M_PI_CH : (sp == 1) ? M_K_CH : M_PROTON;
        double px = lpx->GetValue(t), py = lpy->GetValue(t), pz = lpz->GetValue(t);
        double pt = std::sqrt(px*px + py*py);
        if(pt < ptMin || pt > ptMax) continue;
        double ay = std::fabs(Rapidity(m, px, py, pz));
        double c = px/pt, s = py/pt;                                  // cos(phi), sin(phi)
        if(ay > yBlo && ay < yBhi){                                   // q2,B sub-event
            ev.QBx += c*c - s*s; ev.QBy += 2*c*s; ev.NB++;
        }
        if(sp == 0 && ay < yPOI){                                     // POI
            ev.px.push_back(px); ev.py.push_back(py); ev.c.push_back(c); ev.s.push_back(s);
            ev.q.push_back(qq);
            if(qq > 0) ev.Np++; else ev.Nm++;
        }
    }
    return ev.Np >= 2 && ev.Nm >= 2;
}

// cos(2 phi_p), sin(2 phi_p) of the pair momentum p_a + p_b (same angle as (lA+lB).Phi() in the reference macro)
inline void PairDir(const Event& ev, int a, int b, double& c2, double& s2){
    double X = ev.px[a] + ev.px[b], Y = ev.py[a] + ev.py[b], r2 = X*X + Y*Y;
    c2 = (X*X - Y*Y)/r2; s2 = 2*X*Y/r2;
}

} // namespace ess
#endif
