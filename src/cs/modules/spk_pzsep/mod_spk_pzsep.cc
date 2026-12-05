/* Copyright (c) 2026 M. A. Gallotti Guimaraes (COPPE-UFRJ).      */
/* Distributed under the OpenSeaSeis license (see LICENSE).       */
/* Module SPK_PZSEP: M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026  */

#include "cseis_includes.h"
#include "csSeismicReader.h"
#include <cstring>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include <algorithm>

using namespace cseis_system;
using namespace cseis_geolib;
using namespace std;

/**
 * CSEIS - Seabed Seismic Processing System
 * Module: SPK_PZSEP
 *
 * PZ summation of an OBN receiver gather in one module: separation of the
 * down-going (Z + F*P) and up-going (Z - F*P) wavefields. It replaces the chain
 *   SPK_LSQFIX2 (direct-arrival window, P and Z) -> SPK_LSQMATCH (filter P -> Z)
 *   -> SPK_MFILT2 (F*P) -> SPK_ADDFILE (Z + F*P) / difference (Z - F*P) -> QC
 * with the same numerics:
 *  - window of the direct arrival on the near traces (|offset| < RNGMAX):
 *    tt = 1000*sqrt((GWDE/VEL)^2 + (RANG/VEL)^2) + WSTART, kept in [tt, tt+WLEN] (lsqfix2)
 *  - Wiener filter F of length LEN (centred: PRED = -LEN/2), PDIAG % white noise,
 *    designed on the first DESIGN_LEN ms of the windowed traces so that F*P ~ Z
 *    (lsqmatch: autocorrelation of P, cross-correlation Z x P, Levinson)
 *  - one filter per node: the first one computed (as lsqmatch 'filter first'),
 *    the first valid one, or the mean of the valid ones
 *  - F applied to the whole hydrophone traces, centred on coefficient LEN/2+1 (mfilt2)
 * The flow carries the VERTICAL geophone (Z); the HYDROPHONE (P) is read from
 * 'hydrophone', same traces in the same order (as ONLINE2 of lsqmatch).
 * Output: down = Z + F*P, up = Z - F*P, fp = F*P (times SCALE; SCALE 0.5 gives the
 * one-way fields), or qc = panels Z, P, F*P, Z - F*P of the window traces.
 */

namespace mod_spk_pzsep {
  enum { OUT_DOWN = 1, OUT_UP = 2, OUT_FP = 3, OUT_QC = 4 };
  enum { FILT_FIRST = 1, FILT_FIRSTVALID = 2, FILT_MEAN = 3 };
  struct VariableStruct {
    int    output, filtMode;
    int    nt, nflt, ndes, ntqc;
    float  sr, pdiag, scale;
    double rngmax, vel, wstart, wlen;
    int    idOff, idDep, idRec, idPanel;
    std::string pFile, filterFile, recHeader;
    csSeismicReader* reader;
    csTraceHeaderDef* hdef2;
    char*  hdrBlock;
    int    ntP;
    csTraceGather* gather;
  };
}
using namespace mod_spk_pzsep;

//---------------------------------------------------------------- numeric routines of SPK_LSQMATCH (1-based, as Fortran)
// CORRELG: C(LA:LB) = A correl B ; c points to C(LA)
static void pz_correlg( float const* A, int N, float const* B, int M, float* c, int LA, int LB ) {
  for( int i = LA; i <= LB; i++ ) c[i-LA] = 0.0f;
  for( int I = std::max(1, LA-N+1); I <= std::min(M, LB); I++ ) {
    int MK = std::max(I, LA), K = MK-I+1, IB = M-I+1;
    for( int J = MK; J <= std::min(N+I-1, LB); J++ ) { c[J-LA] = B[IB-1]*A[K-1] + c[J-LA]; K++; }
  }
}
// LEVI: symmetric Toeplitz solve (A(1..N), Y destroyed, X result), N > 0
static int pz_levi( float* A, int N, float* Y, float* X ) {
  int ier = 0;
  if( A[0] == 0.0f ) return 1;
  X[0] = Y[0]/A[0];
  Y[0] = A[0];
  for( int now = 2; now <= N; now++ ) {
    double temp = A[now-1], dot = temp, hold = Y[now-1];
    hold = hold - temp*X[0];
    for( int i = 2, k = now; i < now; i++ ) { k--; temp = A[k-1]; dot -= temp*Y[i-1]; hold -= temp*X[i-1]; }
    double bet = -dot/Y[0];
    if( fabs(bet) >= 1.0 ) ier = 1;
    Y[0] = (float)( Y[0] + bet*dot );
    Y[now-1] = (float)(-bet);
    for( int i = 2, k = now; ; ) { k--; if( i > k ) break; double d = Y[i-1], t = Y[k-1];
      Y[i-1] = (float)( d + bet*t ); Y[k-1] = (float)( t + bet*d ); i++; }
    bet = hold/Y[0];
    X[now-1] = (float)bet;
    for( int i = 2, k = now; i <= now; i++ ) { k--; X[k-1] = (float)( X[k-1] - bet*Y[i-1] ); }
  }
  return ier;
}
// design of lsqmatch with PRED = -(LEN/2): F such that F*P ~ Z, on liw samples; returns ier
static int pz_design( float const* P, float const* Z, int liw, int nflt, float pdiag, float* f ) {
  int nflth = nflt/2, nfltm = nflt-1;
  std::vector<float> r( nflt ), y( nflt );
  pz_correlg( P, liw, P, liw, &r[0], liw, liw+nfltm );
  pz_correlg( Z, liw, P, liw, &y[0], liw-nflth, liw-nflth+nfltm );
  if( pdiag != 0.0f ) r[0] = r[0]*(1.0f + pdiag/100.0f);
  for( int i = 0; i < nflt; i++ ) f[i] = 0.0f;
  return pz_levi( &r[0], nflt, &y[0], f );
}
// mfilt2: out(k) = sum f(K) tr(I), K+I-1 = nf/2+k (centred on coefficient nf/2+1)
static void pz_apply( float const* f, int nf, float const* tr, int nt, float* out ) {
  int nf2 = nf/2;
  for( int k = 1; k <= nt; k++ ) {
    int jj = nf2 + k;
    double acc = 0.0;
    for( int i = std::max( 1, jj-nf+1 ); i <= std::min( nt, jj ); i++ ) acc += f[jj-i]*tr[i-1];
    out[k-1] = (float)acc;
  }
}
static void pz_writeFilter( std::string const& fn, std::vector<float> const& f, int nfilt, csLogWriter* writer ) {
  FILE* fo = fopen( fn.c_str(), "wb" );
  if( fo == NULL ) { writer->warning("Cannot write filter file '%s'", fn.c_str()); return; }
  struct { int nf, ntr, nrec; float sr; } h = { (int)f.size(), nfilt, 1, 1.0f };
  int n = 16; fwrite( &n, 4, 1, fo ); fwrite( &h, 1, 16, fo ); fwrite( &n, 4, 1, fo );
  n = 4*(int)f.size(); fwrite( &n, 4, 1, fo ); fwrite( &f[0], 4, f.size(), fo ); fwrite( &n, 4, 1, fo );
  fclose( fo );
}

//---------------------------------------------------------------- init
void init_mod_spk_pzsep_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer )
{
  csExecPhaseDef*   edef = env->execPhaseDef;
  csSuperHeader*    shdr = env->superHeader;
  csTraceHeaderDef* hdef = env->headerDef;
  VariableStruct* v = new VariableStruct();
  edef->setVariables( v );
  edef->setTraceSelectionMode( TRCMODE_FIXED, 1 );
  v->reader = NULL; v->hdef2 = NULL; v->hdrBlock = NULL; v->gather = NULL;

  std::string text;
  v->output = OUT_DOWN;
  if( param->exists("output") ) {
    param->getString( "output", &text );
    if( text == "down" ) v->output = OUT_DOWN;
    else if( text == "up" ) v->output = OUT_UP;
    else if( text == "fp" ) v->output = OUT_FP;
    else if( text == "qc" ) v->output = OUT_QC;
    else writer->error("Unknown option for 'output': %s (down, up, fp, qc)", text.c_str());
  }
  v->filtMode = FILT_FIRST;
  if( param->exists("filter") ) {
    param->getString( "filter", &text );
    if( text == "first" ) v->filtMode = FILT_FIRST;
    else if( text == "first_valid" ) v->filtMode = FILT_FIRSTVALID;
    else if( text == "mean" ) v->filtMode = FILT_MEAN;
    else writer->error("Unknown option for 'filter': %s (first, first_valid, mean)", text.c_str());
  }
  float f, len = 41.0f, pdiag = 2.0f, dlen = 2000.0f, scale = 1.0f, qclen = 2000.0f;
  v->rngmax = 500.; v->vel = 1500.; v->wstart = -100.; v->wlen = 200.;
  if( param->exists("rngmax") ) { param->getFloat("rngmax", &f); v->rngmax = f; }
  if( param->exists("vel") )    { param->getFloat("vel", &f);    v->vel = f; }
  if( param->exists("wstart") ) { param->getFloat("wstart", &f); v->wstart = f; }
  if( param->exists("wlen") )   { param->getFloat("wlen", &f);   v->wlen = f; }
  if( param->exists("len") )    param->getFloat("len", &len);
  if( param->exists("pdiag") )  param->getFloat("pdiag", &pdiag);
  if( param->exists("design_len") ) param->getFloat("design_len", &dlen);
  if( param->exists("scale") )  param->getFloat("scale", &scale);
  if( param->exists("qc_len") ) param->getFloat("qc_len", &qclen);
  if( v->rngmax <= 0. ) writer->error("RNGMAX must be > 0");
  if( v->vel <= 0. ) writer->error("VEL must be > 0");
  if( v->wlen <= 0. ) writer->error("WLEN must be > 0");

  v->nt = shdr->numSamples; v->sr = shdr->sampleInt;
  v->nflt = (int)len;
  if( v->nflt >= v->nt/2 ) v->nflt = v->nt/2 - 1;
  if( v->nflt < 1 ) writer->error("LEN must be >= 1");
  v->pdiag = pdiag;
  v->ndes = (int)lround( dlen/v->sr );
  if( v->ndes <= 0 || v->ndes > v->nt ) v->ndes = v->nt;
  if( v->ndes <= v->nflt ) writer->error("DESIGN_LEN (%d samples) must be longer than LEN (%d)", v->ndes, v->nflt);
  v->scale = scale;
  v->ntqc = (int)lround( qclen/v->sr ) + 1;
  if( v->ntqc <= 1 || v->ntqc > v->nt ) v->ntqc = v->nt;

  string name = hdef->headerExists("spk_rang") ? "spk_rang" : "offset";
  if( param->exists("hdr_offset") ) param->getString("hdr_offset", &name);
  if( !hdef->headerExists(name) ) writer->error("Offset header '%s' (SEISPAK RANG) not found: set hdr_offset", name.c_str());
  v->idOff = hdef->headerIndex( name );
  string nameOff = name;
  name = hdef->headerExists("spk_gwde") ? "spk_gwde" : "rec_wdep";
  if( param->exists("hdr_depth") ) param->getString("hdr_depth", &name);
  if( !hdef->headerExists(name) ) writer->error("Receiver water depth header '%s' (SEISPAK GWDE) not found: set hdr_depth", name.c_str());
  v->idDep = hdef->headerIndex( name );
  string nameDep = name;
  v->idRec = -1;
  if( param->exists("record_header") ) {
    param->getString( "record_header", &v->recHeader );
    if( !hdef->headerExists(v->recHeader) ) writer->error("Record header '%s' not found", v->recHeader.c_str());
    v->idRec = hdef->headerIndex( v->recHeader );
  }
  v->filterFile = "";
  if( param->exists("filter_file") ) param->getString("filter_file", &v->filterFile);

  // hydrophone (P), as ONLINE2 of lsqmatch
  if( !param->exists("hydrophone") ) writer->error("Parameter 'hydrophone' (P file, .cseis, same traces as the flow = vertical Z) is required");
  param->getString( "hydrophone", &v->pFile );
  v->hdef2 = new csTraceHeaderDef( hdef );
  v->reader = new csSeismicReader( v->pFile, false, 1 );
  csSuperHeader shdr2; int blk = 0;
  if( !v->reader->readFileHeader( &shdr2, v->hdef2, &blk ) ) writer->error("Cannot read file header of '%s'", v->pFile.c_str());
  v->hdef2->resetByteLocation();
  v->hdrBlock = new char[ blk + 8 ];
  v->ntP = shdr2.numSamples;
  if( fabs( shdr2.sampleInt - v->sr ) > 1e-4 ) writer->error("Hydrophone '%s' has sample interval %g, the flow (Z) %g", v->pFile.c_str(), shdr2.sampleInt, v->sr);
  if( v->ntP != v->nt ) writer->warning("Hydrophone has %d samples, the flow (Z) %d: missing samples are zero", v->ntP, v->nt);

  v->gather = new csTraceGather( hdef );
  v->idPanel = -1;
  if( v->output == OUT_QC ) {
    if( !hdef->headerExists("pz_panel") ) hdef->addHeader( TYPE_INT, "pz_panel", "SPK_PZSEP QC panel: 1 Z, 2 P, 3 F*P, 4 Z-F*P" );
    v->idPanel = hdef->headerIndex( "pz_panel" );
    shdr->numSamples = v->ntqc;
  }

  char const* outName[] = { "", "down = Z + F*P", "up = Z - F*P", "F*P", "QC panels Z, P, F*P, Z - F*P (window traces)" };
  char const* fName[] = { "", "first (as SPK_LSQMATCH 'filter first')", "first valid", "mean of the valid filters" };
  writer->line("  Flow = vertical geophone Z;  hydrophone P from '%s' (%d traces, %d samples)", v->pFile.c_str(), v->reader->numTraces(), v->ntP);
  writer->line("  Output: %s", outName[v->output]);
  if( v->output != OUT_QC && v->scale != 1.0f ) writer->line("  Output scaled by %g", v->scale);
  writer->line("  Window: |%s| < %g, [tt%+g, tt%+g] ms, tt = sqrt((%s/%g)^2 + (offset/%g)^2)", nameOff.c_str(), v->rngmax,
               v->wstart, v->wstart+v->wlen, nameDep.c_str(), v->vel, v->vel);
  writer->line("  Filter P -> Z: LEN %d (centred), PDIAG %g %%, designed on the first %d samples (%g ms); %s",
               v->nflt, v->pdiag, v->ndes, v->ndes*v->sr, fName[v->filtMode]);
  if( v->idRec >= 0 ) writer->line("  One filter per record of header '%s'", v->recHeader.c_str());
  else writer->line("  One filter for the whole input (one node per run)");
  if( !v->filterFile.empty() ) writer->line("  Filter written to '%s' (SPK_MFILT2 format)", v->filterFile.c_str());
}

//---------------------------------------------------------------- exec
void exec_mod_spk_pzsep_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer )
{
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  csExecPhaseDef* edef = env->execPhaseDef;
  csTraceHeaderDef const* hdef = env->headerDef;
  if( !edef->isLastCall() ) {
    traceGather->moveTracesTo( 0, traceGather->numTraces(), v->gather );
    edef->setTracesAreWaiting();
    return;
  }
  int ntr = v->gather->numTraces();
  if( ntr == 0 ) return;
  int nt = v->nt, nf = v->nflt;

  // hydrophone traces, same order as the flow
  std::vector<float> P( (size_t)ntr*nt, 0.0f ), buf( std::max( nt, v->ntP ) + 8, 0.0f );
  for( int k = 0; k < ntr; k++ ) {
    for( size_t j = 0; j < buf.size(); j++ ) buf[j] = 0.0f;
    if( !v->reader->readTrace( &buf[0], v->hdrBlock, v->ntP ) )
      writer->error("Hydrophone file has %d traces, fewer than the flow (%d)", k, ntr);
    memcpy( &P[(size_t)k*nt], &buf[0], nt*sizeof(float) );
  }
  if( v->reader->numTraces() > ntr ) writer->warning("Hydrophone file has %d traces, the flow %d: the extra traces are ignored", v->reader->numTraces(), ntr);

  // records (nodes)
  std::vector<int> recStart;
  double prev = 0;
  for( int k = 0; k < ntr; k++ ) {
    if( v->idRec < 0 ) { if( k == 0 ) recStart.push_back( 0 ); continue; }
    double h = v->gather->trace(k)->getTraceHeader()->doubleValue( v->idRec );
    if( k == 0 || h != prev ) recStart.push_back( k );
    prev = h;
  }
  int nrecs = (int)recStart.size();
  recStart.push_back( ntr );

  std::vector<float> out( (size_t)ntr*nt, 0.0f );
  // QC traces: for each record, panels 1..4 of its window traces
  std::vector<int> qcTrace, qcPanel; std::vector<float> qcData;

  for( int ir = 0; ir < nrecs; ir++ ) {
    int k0 = recStart[ir], k1 = recStart[ir+1];
    // 1. window of the direct arrival (lsqfix2) on the near traces
    std::vector<int> win;
    std::vector<float> Zw, Pw;
    for( int k = k0; k < k1; k++ ) {
      csTraceHeader* th = v->gather->trace(k)->getTraceHeader();
      double rng = th->doubleValue( v->idOff );
      if( !( fabs(rng) < v->rngmax ) ) continue;
      double t0 = th->doubleValue( v->idDep )/v->vel;
      double tt = 1000.*sqrt( t0*t0 + pow( rng/v->vel, 2 ) ) + v->wstart;
      float const* z = v->gather->trace(k)->getTraceSamples();
      float const* p = &P[(size_t)k*nt];
      size_t o = Zw.size();
      Zw.resize( o + nt, 0.0f ); Pw.resize( o + nt, 0.0f );
      for( int j = 0; j < nt; j++ ) {
        double t = j*v->sr;
        if( t >= tt && t <= tt + v->wlen ) { Zw[o+j] = z[j]; Pw[o+j] = p[j]; }
      }
      // lsqmatch: zero ONLINE1 (Z) trace -> ONLINE2 (P) zeroed
      float dmax = 0.0f;
      for( int j = 0; j < nt; j++ ) dmax = std::max( dmax, fabsf( Zw[o+j] ) );
      if( dmax < .001f ) for( int j = 0; j < nt; j++ ) Pw[o+j] = 0.0f;
      win.push_back( k );
    }
    int nwin = (int)win.size();
    // 2. filter P -> Z (lsqmatch), one per record
    std::vector<float> F( nf, 0.0f ), fk( nf );
    std::vector<double> fsum( nf, 0.0 );
    int nvalid = 0, nier = 0; bool have = false;
    for( int i = 0; i < nwin; i++ ) {
      int ier = pz_design( &Pw[(size_t)i*nt], &Zw[(size_t)i*nt], v->ndes, nf, v->pdiag, &fk[0] );
      bool zero = true;
      for( int j = 0; j < nf; j++ ) if( fk[j] != 0.0f ) { zero = false; break; }
      bool valid = ( ier == 0 && !zero );
      if( !valid ) nier++;
      if( v->filtMode == FILT_FIRST && !have ) { F = fk; have = true; }
      if( v->filtMode == FILT_FIRSTVALID && !have && valid ) { F = fk; have = true; }
      if( valid ) { for( int j = 0; j < nf; j++ ) fsum[j] += fk[j]; nvalid++; }
    }
    if( v->filtMode == FILT_MEAN && nvalid > 0 ) { for( int j = 0; j < nf; j++ ) F[j] = (float)( fsum[j]/nvalid ); have = true; }
    bool fzero = true;
    for( int j = 0; j < nf; j++ ) if( F[j] != 0.0f ) { fzero = false; break; }
    csTraceHeader* th0 = v->gather->trace(k0)->getTraceHeader();
    if( nwin == 0 ) writer->warning("Record %d: no trace with |offset| < %g: no filter, F*P = 0 (output = Z)", ir+1, v->rngmax);
    else if( fzero ) writer->warning("Record %d: the filter is zero (first window trace without signal?): F*P = 0. Try filter first_valid or mean", ir+1);

    // 3. QC numbers in the window: correlation Z x F*P and residual energy
    double szz = 0, sff = 0, szf = 0, srr = 0;
    std::vector<float> fpw( nt );
    for( int i = 0; i < nwin; i++ ) {
      float const* zw = &Zw[(size_t)i*nt];
      pz_apply( &F[0], nf, &Pw[(size_t)i*nt], nt, &fpw[0] );
      for( int j = 0; j < nt; j++ ) {
        szz += (double)zw[j]*zw[j]; sff += (double)fpw[j]*fpw[j]; szf += (double)zw[j]*fpw[j];
        double r = zw[j] - fpw[j]; srr += r*r;
      }
      if( v->output == OUT_QC ) {
        for( int panel = 1; panel <= 4; panel++ ) {
          qcTrace.push_back( win[i] ); qcPanel.push_back( panel );
          size_t o = qcData.size(); qcData.resize( o + v->ntqc );
          for( int j = 0; j < v->ntqc; j++ ) {
            float val = ( panel == 1 ) ? zw[j] : ( panel == 2 ) ? Pw[(size_t)i*nt+j] : ( panel == 3 ) ? fpw[j] : zw[j]-fpw[j];
            qcData[o+j] = val;
          }
        }
      }
    }
    // QC order as the old flow 5-QC: all Z, then all P, then F*P, then Z - F*P
    if( v->output == OUT_QC && nwin > 0 ) {
      size_t n0 = qcTrace.size() - 4*(size_t)nwin;
      std::vector<int> t2( 4*nwin ), p2( 4*nwin ); std::vector<float> d2( (size_t)4*nwin*v->ntqc );
      for( int panel = 1; panel <= 4; panel++ ) for( int i = 0; i < nwin; i++ ) {
        size_t src = n0 + (size_t)i*4 + (panel-1), dst = (size_t)(panel-1)*nwin + i;
        t2[dst] = qcTrace[src]; p2[dst] = qcPanel[src];
        memcpy( &d2[dst*v->ntqc], &qcData[src*v->ntqc], v->ntqc*sizeof(float) );
      }
      for( int i = 0; i < 4*nwin; i++ ) { qcTrace[n0+i] = t2[i]; qcPanel[n0+i] = p2[i]; }
      memcpy( &qcData[n0*v->ntqc], &d2[0], d2.size()*sizeof(float) );
    }
    double corr = ( szz > 0 && sff > 0 ) ? szf/sqrt(szz*sff) : 0.0;
    double resid = ( szz > 0 ) ? sqrt(srr/szz) : 0.0;
    double fmax = 0; int jmax = 0;
    for( int j = 0; j < nf; j++ ) if( fabs(F[j]) > fmax ) { fmax = fabs(F[j]); jmax = j; }
    writer->line("  Record %d (traces %d-%d, first offset %g): %d window traces, %d filters not valid; filter peak %.4g at lag %d; "
                 "window: corr(Z, F*P) %.3f, rms(Z-F*P)/rms(Z) %.3f", ir+1, k0+1, k1, th0->doubleValue( v->idOff ), nwin, nier,
                 F[jmax], jmax - nf/2, corr, resid);
    if( !v->filterFile.empty() ) {
      std::string fn = v->filterFile;
      if( nrecs > 1 ) { char s[32]; snprintf( s, 32, "_%d", ir+1 ); fn += s; }
      pz_writeFilter( fn, F, std::max(nwin,1), writer );
    }

    // 4. F applied to the whole hydrophone traces (mfilt2) and summed with Z
    if( v->output != OUT_QC ) {
      std::vector<float> fp( nt );
      for( int k = k0; k < k1; k++ ) {
        float const* z = v->gather->trace(k)->getTraceSamples();
        pz_apply( &F[0], nf, &P[(size_t)k*nt], nt, &fp[0] );
        float* o = &out[(size_t)k*nt];
        for( int j = 0; j < nt; j++ ) {
          float val = ( v->output == OUT_DOWN ) ? z[j] + fp[j] : ( v->output == OUT_UP ) ? z[j] - fp[j] : fp[j];
          o[j] = v->scale*val;
        }
      }
    }
  }

  if( v->output != OUT_QC ) {
    for( int k = 0; k < ntr; k++ ) memcpy( v->gather->trace(k)->getTraceSamples(), &out[(size_t)k*nt], nt*sizeof(float) );
    v->gather->moveTracesTo( 0, ntr, traceGather );
    writer->line("  %d records, %d traces written", nrecs, ntr);
  }
  else {
    int nq = (int)qcTrace.size();
    if( nq > 0 ) {
      traceGather->createTraces( 0, nq, hdef, v->ntqc );
      for( int i = 0; i < nq; i++ ) {
        csTrace* t = traceGather->trace(i);
        t->getTraceHeader()->copyFrom( v->gather->trace( qcTrace[i] )->getTraceHeader() );
        t->getTraceHeader()->setIntValue( v->idPanel, qcPanel[i] );
        memcpy( t->getTraceSamples(), &qcData[(size_t)i*v->ntqc], v->ntqc*sizeof(float) );
      }
    }
    writer->line("  QC: %d traces (4 panels of the window traces), %d samples", nq, v->ntqc);
    v->gather->freeAllTraces();
  }
}

//---------------------------------------------------------------- params
void params_mod_spk_pzsep_( csParamDef* pdef ) {
  pdef->setModule( "SPK_PZSEP", "PZ summation: up-going and down-going wavefields of an OBN receiver gather",
                   "The flow is the vertical geophone (Z), 'hydrophone' the pressure (P) with the same traces. A Wiener filter F (P -> Z) "
                   "is designed on the direct arrival of the near traces and applied to the whole P traces: down = Z + F*P, up = Z - F*P. "
                   "Same numerics as the chain SPK_LSQFIX2 + SPK_LSQMATCH + SPK_MFILT2 + SPK_ADDFILE." );
  pdef->addParam( "hydrophone", "Hydrophone (P) file, .cseis, same traces in the same order as the flow (Z)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "File name" );
  pdef->addParam( "output", "Output", NUM_VALUES_FIXED );
  pdef->addValue( "down", VALTYPE_OPTION );
  pdef->addOption( "down", "Down-going: Z + F*P" );
  pdef->addOption( "up", "Up-going: Z - F*P" );
  pdef->addOption( "fp", "Matched hydrophone F*P" );
  pdef->addOption( "qc", "Panels Z, P, F*P, Z - F*P of the window traces (header pz_panel 1..4), QC_LEN ms" );
  pdef->addParam( "scale", "Output scale (0.5: one-way fields instead of 2 x down / 2 x up)", NUM_VALUES_FIXED );
  pdef->addValue( "1", VALTYPE_NUMBER, "Scale" );
  pdef->addParam( "rngmax", "Filter design: traces with |offset| < RNGMAX [m] (SPK_LSQFIX2)", NUM_VALUES_FIXED );
  pdef->addValue( "500", VALTYPE_NUMBER, "RNGMAX" );
  pdef->addParam( "vel", "Water velocity for the direct arrival [m/s]", NUM_VALUES_FIXED );
  pdef->addValue( "1500", VALTYPE_NUMBER, "VEL" );
  pdef->addParam( "wstart", "Window start relative to the direct arrival [ms]", NUM_VALUES_FIXED );
  pdef->addValue( "-100", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "wlen", "Window length [ms]", NUM_VALUES_FIXED );
  pdef->addValue( "200", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "hdr_offset", "Offset header (SEISPAK RANG)", NUM_VALUES_FIXED, "Default: spk_rang, else offset" );
  pdef->addValue( "spk_rang", VALTYPE_STRING, "Header name" );
  pdef->addParam( "hdr_depth", "Receiver water depth header (SEISPAK GWDE)", NUM_VALUES_FIXED, "Default: spk_gwde, else rec_wdep" );
  pdef->addValue( "spk_gwde", VALTYPE_STRING, "Header name" );
  pdef->addParam( "len", "Filter length [samples] (centred, PRED = -LEN/2)", NUM_VALUES_FIXED );
  pdef->addValue( "41", VALTYPE_NUMBER, "LEN" );
  pdef->addParam( "pdiag", "Percent added to the zero lag of the autocorrelation", NUM_VALUES_FIXED );
  pdef->addValue( "2", VALTYPE_NUMBER, "PDIAG [%]" );
  pdef->addParam( "design_len", "Filter design on the first DESIGN_LEN ms of the window traces (as TINWL of SPK_LSQMATCH)", NUM_VALUES_FIXED );
  pdef->addValue( "2000", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "filter", "Filter of the node", NUM_VALUES_FIXED );
  pdef->addValue( "first", VALTYPE_OPTION );
  pdef->addOption( "first", "First window trace (as SPK_LSQMATCH 'filter first': same result as the old chain)" );
  pdef->addOption( "first_valid", "First window trace whose filter is valid (non-zero, Levinson OK)" );
  pdef->addOption( "mean", "Mean of the valid filters of all window traces" );
  pdef->addParam( "filter_file", "Write the filter (SPK_MFILT2 / SEISPAK FILTER format); with record_header: FILE_1, FILE_2 ...", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "File name" );
  pdef->addParam( "record_header", "Header that identifies a node: one filter per node (default: the whole input is one node)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "Header name" );
  pdef->addParam( "qc_len", "Output length for output qc [ms]", NUM_VALUES_FIXED );
  pdef->addValue( "2000", VALTYPE_NUMBER, "ms" );
}

bool start_exec_mod_spk_pzsep_( csExecPhaseEnv* env, csLogWriter* writer ) { return true; }
void cleanup_mod_spk_pzsep_( csExecPhaseEnv* env, csLogWriter* writer ) {
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  if( v == NULL ) return;
  if( v->gather != NULL ) { delete v->gather; v->gather = NULL; }
  delete v->reader; delete v->hdef2; delete [] v->hdrBlock;
  delete v; v = NULL;
}
extern "C" void _params_mod_spk_pzsep_( csParamDef* pdef ) { params_mod_spk_pzsep_( pdef ); }
extern "C" void _init_mod_spk_pzsep_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer ) { init_mod_spk_pzsep_( param, env, writer ); }
extern "C" bool _start_exec_mod_spk_pzsep_( csExecPhaseEnv* env, csLogWriter* writer ) { return start_exec_mod_spk_pzsep_( env, writer ); }
extern "C" void _exec_mod_spk_pzsep_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer ) {
  exec_mod_spk_pzsep_( traceGather, port, numTrcToKeep, env, writer );
}
extern "C" void _cleanup_mod_spk_pzsep_( csExecPhaseEnv* env, csLogWriter* writer ) { cleanup_mod_spk_pzsep_( env, writer ); }
