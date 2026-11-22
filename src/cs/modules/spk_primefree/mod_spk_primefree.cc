/* Copyright (c) 2026 M. A. Gallotti Guimaraes (COPPE-UFRJ).      */
/* Distributed under the OpenSeaSeis license (see LICENSE).       */
/* Module SPK_PRIMEFREE: M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

#include "cseis_includes.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

using namespace cseis_system;
using namespace cseis_geolib;
using namespace std;

/**
 * CSEIS - Seabed Seismic Processing System
 * Module: SPK_PRIMEFREE
 *
 * Wave-equation prediction of the water-bottom multiple of OBN receiver gathers,
 * from SEISPAK program primefree3 (D. Sukup). Each ensemble is one node gather
 * already on a regular shot grid (SPK_SHOTBIN output: NX x NY traces, x fastest).
 * The gather, as recorded at the surface (shot positions), is taken to the
 * frequency domain and each frequency is continued down to the water bottom with
 * 3D phase shift in water velocity; the field is kept at every point as the
 * continuation passes its water-bottom depth, then -R times the kept field is
 * injected back and continued up to the surface. The output replaces the samples
 * with the predicted multiple only (one extra leg surface -> water bottom ->
 * surface); subtract it with SPK_LSQMATCH (type 1).
 * Water-bottom depth: first sample of the SEISPAK ONL velocity model with
 * v >= WB_VEL, at the position of each bin. Continuation steps as primefree3:
 * ITZR*DDZ down to the shallowest water bottom, DDZ steps across the water-bottom
 * depth range with a static (zwb-z)/(v*dt) inside the step; absorbing boundary
 * of 30 (large steps) and 20 (small steps) traces. Fortran in fortran/spkpf.f,
 * with the thread-safe routines of SPK_3DBCPMIG.
 *
 * Changes to the original, marked SEASEIS:
 *  - Frequency planes in memory instead of the scratch files WSCR1/WINF/MULT;
 *    one frequency per OpenMP thread (same result for any number of threads).
 *  - Water-bottom depths from the velocity model (DVSVELS in the original).
 *  - Zero padding around the grid (PAD traces) and in time (TPAD): primefree3
 *    used the 2-3-5 size just above NX, NY, NT, so the delayed multiple could wrap
 *    around to the start of the record.
 *  - Optional window around the node (WIN_NX x WIN_NY bins) to process only the
 *    part of the grid with data.
 */

extern "C" {
  void spkpfthr_( int* n );
  void spkpf_( float* d, int* nt, int* nxw, int* nyw, int* ix0, int* iy0, int* nx, int* ny, int* nt1, int* nl, int* nh,
               float* dt, float* dx, float* dy, float* zwb, float* vw, float* ddz, int* itzr, float* refl, int* lbx1, int* lbx2,
               float* yf, float* wk, int* nwk, int* nthr, int* info );
  void fac235_( int* n, int* ifax );
}

namespace mod_spk_primefree {
  struct VariableStruct {
    int    nx, ny, itzr, pad, winx, winy, nthr, lbx1, lbx2, nt;
    double xll, yll, xlr, ylr, dx, dy;
    float  vw, ddz, refl, frq1, frq2, tpad, sr, wbVel, wbShift;
    std::vector<float> wbMap;            // water-bottom depth on the data grid (nx*ny)
    std::string hdrGx, hdrGy;
    int    iens;
  };
  static int const BASE = 12;
  static inline float getF( char const* p, bool sw ) {
    char b[4]; memcpy(b,p,4); if(sw){ char c=b[0];b[0]=b[3];b[3]=c; c=b[1];b[1]=b[2];b[2]=c; }
    float v; memcpy(&v,b,4); return v;
  }
  static inline int getI( char const* p, bool sw ) {
    char b[4]; memcpy(b,p,4); if(sw){ char c=b[0];b[0]=b[3];b[3]=c; c=b[1];b[1]=b[2];b[2]=c; }
    int v; memcpy(&v,b,4); return v;
  }
  static inline short getS( char const* p, bool sw ) {
    char b[2]; memcpy(b,p,2); if(sw){ char c=b[0];b[0]=b[1];b[1]=c; }
    short v; memcpy(&v,b,2); return v;
  }
  // Water-bottom depth of every trace of a SEISPAK ONL velocity file (NBYTE 2 or 4), read trace by trace:
  // first sample with v >= vth, depth k*dz. wb has hmt*hmr values (DPN fastest).
  std::string readWB( std::string const& fname, float vth, int* hmtOut, int* hmrOut, float* dzOut, std::vector<float>* wb ) {
    FILE* fp = fopen( fname.c_str(), "rb" );
    if( fp == NULL ) return "cannot open file";
    char hd[BASE + 200];
    if( fread( hd, 1, sizeof(hd), fp ) != sizeof(hd) || strncmp(hd,"ICE",3) != 0 ) { fclose(fp); return "not a SEISPAK file (no 'ICE' signature)"; }
    char const* d = &hd[BASE];
    bool sw = false;
    int lh = getI(d+4,false);
    if( !(lh >= 0 && lh < 10000) ) { sw = true; lh = getI(d+4,true); }
    int ifw0 = getI(d,sw), nt = getI(d+8,sw), nbyte = getI(d+32,sw);
    float dz = getF(d+12,sw), hmt = getF(d+16,sw), hmr = getF(d+20,sw);
    if( nbyte == 0 ) nbyte = 4;
    int ihmt = (int)(hmt+0.5f), ihmr = (int)(hmr+0.5f), ntr = ihmt*ihmr;
    if( nt <= 0 || ntr <= 0 || ifw0 < 21 ) { fclose(fp); return "implausible header directory"; }
    long long rec;
    if( nbyte == 4 ) rec = 4LL*(lh+nt);
    else if( nbyte == 2 ) rec = 4LL*(lh + nt/2 + ((nt%2==0)?1:2));
    else { fclose(fp); return "only NBYTE 2 and 4 supported for velocity files"; }
    long long first = BASE + 4LL*(ifw0-1);
    std::vector<char> buf( rec );
    wb->assign( ntr, 0.0f );
    if( fseeko( fp, first, SEEK_SET ) != 0 ) { fclose(fp); return "file truncated"; }
    for( int k = 0; k < ntr; k++ ) {
      if( fread( &buf[0], 1, rec, fp ) != (size_t)rec ) { fclose(fp); return "file truncated"; }
      char const* p = &buf[4*lh];
      int kwb = nt - 1;
      if( nbyte == 4 ) {
        for( int i = 0; i < nt; i++ ) if( getF(p+4*i,sw) >= vth ) { kwb = i; break; }
      }
      else {
        float fac = getF(p,sw);
        char const* s = p + 4 + ((nt%2) ? 2 : 0);
        if( fac > 1e-30f ) for( int i = 0; i < nt; i++ ) if( getS(s+2*i,sw)/fac >= vth ) { kwb = i; break; }
      }
      (*wb)[k] = kwb*dz;
    }
    fclose(fp);
    *hmtOut = ihmt; *hmrOut = ihmr; *dzOut = dz;
    return "";
  }
  int fac235( int n ) { int ifax[5]; fac235_( &n, ifax ); return ifax[0]; }
}
using namespace mod_spk_primefree;

//*************************************************************************************************
void init_mod_spk_primefree_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer )
{
  csExecPhaseDef*   edef = env->execPhaseDef;
  csSuperHeader*    shdr = env->superHeader;
  csTraceHeaderDef* hdef = env->headerDef;
  VariableStruct* v = new VariableStruct();
  edef->setVariables( v );
  edef->setTraceSelectionMode( TRCMODE_ENSEMBLE );

  v->nx = v->ny = 0; v->itzr = 10; v->pad = 30; v->winx = v->winy = 0; v->nthr = 0; v->lbx1 = 30; v->lbx2 = 20;
  v->dx = v->dy = 0; v->xll = v->yll = v->xlr = v->ylr = 0;
  v->vw = 1500.0f; v->ddz = 5.0f; v->refl = 1.0f; v->frq1 = v->frq2 = 0; v->tpad = -1.0f; v->wbVel = -1.0f; v->wbShift = 0.0f;
  v->hdrGx = "rec_x"; v->hdrGy = "rec_y"; v->iens = 0;

  param->getInt( "nx", &v->nx ); param->getInt( "ny", &v->ny );
  param->getDouble( "dx", &v->dx );
  if( param->exists("dy") ) param->getDouble( "dy", &v->dy ); else v->dy = v->dx;
  param->getDouble( "xll", &v->xll ); param->getDouble( "yll", &v->yll );
  param->getDouble( "xlr", &v->xlr ); param->getDouble( "ylr", &v->ylr );
  param->getFloat( "frq1", &v->frq1 ); param->getFloat( "frq2", &v->frq2 );
  if( param->exists("vwater") ) param->getFloat( "vwater", &v->vw );
  if( param->exists("ddz") )    param->getFloat( "ddz", &v->ddz );
  if( param->exists("itzr") )   param->getInt( "itzr", &v->itzr );
  if( param->exists("refl") )   param->getFloat( "refl", &v->refl );
  if( param->exists("pad") )    param->getInt( "pad", &v->pad );
  if( param->exists("tpad") )   param->getFloat( "tpad", &v->tpad );
  if( param->exists("wb_vel") ) param->getFloat( "wb_vel", &v->wbVel );
  if( param->exists("wb_shift") ) param->getFloat( "wb_shift", &v->wbShift );
  if( param->exists("window") ) { param->getInt( "window", &v->winx, 0 ); param->getInt( "window", &v->winy, 1 ); }
  if( param->exists("hdr_node") ) { param->getString( "hdr_node", &v->hdrGx, 0 ); param->getString( "hdr_node", &v->hdrGy, 1 ); }
  if( param->exists("threads") ) param->getInt( "threads", &v->nthr );
  if( v->wbVel <= 0.0f ) v->wbVel = v->vw + 20.0f;

  if( v->nx < 2 || v->ny < 1 ) writer->error("NX and NY (grid of the input gathers, as SPK_SHOTBIN) are required");
  if( v->dx <= 0 || v->dy <= 0 ) writer->error("DX (and DY) must be > 0");
  if( v->xll == v->xlr && v->yll == v->ylr ) writer->error("XLL/YLL and XLR/YLR must be different points");
  if( v->frq2 <= v->frq1 || v->frq1 < 0 ) writer->error("FRQ1 < FRQ2 required");
  if( v->ddz <= 0 || v->itzr < 1 ) writer->error("DDZ > 0 and ITZR >= 1 required");
  if( v->pad < 0 ) v->pad = 0;
  if( (v->winx > 0 || v->winy > 0) && (!hdef->headerExists(v->hdrGx) || !hdef->headerExists(v->hdrGy)) )
    writer->error("Window around the node: node headers '%s' '%s' not found (hdr_node)", v->hdrGx.c_str(), v->hdrGy.c_str());

  v->nt = shdr->numSamples;
  v->sr = shdr->sampleInt;

  // water bottom from the velocity model, mapped to the data grid
  std::string fname;
  if( !param->exists("vel_file") ) writer->error("Parameter 'vel_file' (SEISPAK ONL velocity model, for the water-bottom depth) is required");
  param->getString( "vel_file", &fname );
  int hmtv, hmrv; float dzv;
  std::vector<float> wbv;
  std::string err = readWB( fname, v->wbVel, &hmtv, &hmrv, &dzv, &wbv );
  if( !err.empty() ) writer->error( "Velocity file '%s': %s", fname.c_str(), err.c_str() );
  double gx0 = v->xll, gy0 = v->yll, gx1 = v->xlr, gy1 = v->ylr, gdx = v->dx, gdy = v->dy;
  if( param->exists("vel_grid") ) {
    param->getDouble( "vel_grid", &gx0, 0 ); param->getDouble( "vel_grid", &gy0, 1 );
    param->getDouble( "vel_grid", &gx1, 2 ); param->getDouble( "vel_grid", &gy1, 3 );
    param->getDouble( "vel_grid", &gdx, 4 ); param->getDouble( "vel_grid", &gdy, 5 );
  }
  double r  = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) ), ux = (v->xlr-v->xll)/r, uy = (v->ylr-v->yll)/r;
  double rv = sqrt( (gx1-gx0)*(gx1-gx0) + (gy1-gy0)*(gy1-gy0) ), uxv = (gx1-gx0)/rv, uyv = (gy1-gy0)/rv;
  v->wbMap.assign( (size_t)v->nx*v->ny, 0.0f );
  int nout = 0;
  float wmin = 1e30f, wmax = 0.0f;
  for( int iy = 0; iy < v->ny; iy++ ) for( int ix = 0; ix < v->nx; ix++ ) {
    double x = v->xll + ix*v->dx*ux - iy*v->dy*uy, y = v->yll + ix*v->dx*uy + iy*v->dy*ux;
    double fx = ( (x-gx0)*uxv + (y-gy0)*uyv )/gdx, fy = ( -(x-gx0)*uyv + (y-gy0)*uxv )/gdy;
    int jx = (int)lrint(fx), jy = (int)lrint(fy);
    if( jx < 0 || jx >= hmtv || jy < 0 || jy >= hmrv ) nout++;
    jx = std::max( 0, std::min( hmtv-1, jx ) ); jy = std::max( 0, std::min( hmrv-1, jy ) );
    float z = wbv[(size_t)jy*hmtv + jx] + v->wbShift;
    v->wbMap[(size_t)iy*v->nx + ix] = z;
    wmin = std::min( wmin, z ); wmax = std::max( wmax, z );
  }
  if( v->tpad < 0 ) v->tpad = 2.0f*wmax/v->vw + 0.5f;
  { int n = v->nthr; spkpfthr_( &n ); v->nthr = n; }

  writer->line("  Grid of the gathers: NX %d NY %d  DX %g DY %g  XLL %.2f YLL %.2f  XLR %.2f YLR %.2f", v->nx, v->ny, v->dx, v->dy, v->xll, v->yll, v->xlr, v->ylr);
  writer->line("  Velocity model %s: %d DPN x %d lines, dz %g;  water bottom = first v >= %g m/s, shift %g m", fname.c_str(), hmtv, hmrv, dzv, v->wbVel, v->wbShift);
  writer->line("  Water bottom on the data grid: %.0f to %.0f m", wmin, wmax);
  if( nout > 0 ) writer->warning("%d bins of the data grid are outside the velocity model: nearest model trace used", nout);
  writer->line("  Water velocity %g m/s  R %g  FRQ %g-%g Hz  steps %g m (large) / %g m (small)  pad %d traces, %g s",
               v->vw, v->refl, v->frq1, v->frq2, v->itzr*v->ddz, v->ddz, v->pad, v->tpad);
  if( v->winx > 0 || v->winy > 0 ) writer->line("  Window around the node: %d x %d bins (node headers %s %s)", v->winx, v->winy, v->hdrGx.c_str(), v->hdrGy.c_str());
  writer->line("  OpenMP threads (frequency loop): %d", v->nthr);
}

//*************************************************************************************************
void exec_mod_spk_primefree_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer )
{
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  csTraceHeaderDef const* hdef = env->headerDef;
  int ntr = traceGather->numTraces();
  if( ntr == 0 ) return;
  v->iens++;
  if( ntr != v->nx*v->ny ) {
    writer->error("Ensemble %d has %d traces, expected NX*NY = %d: input must be one node gather on the regular grid (SPK_SHOTBIN), "
                  "one ensemble per node (ENS_DEFINE)", v->iens, ntr, v->nx*v->ny);
  }
  // window
  int wx0 = 0, wy0 = 0, nxw = v->nx, nyw = v->ny;
  if( v->winx > 0 || v->winy > 0 ) {
    csTraceHeader const* th = traceGather->trace(0)->getTraceHeader();
    double gx = th->doubleValue( hdef->headerIndex(v->hdrGx) ), gy = th->doubleValue( hdef->headerIndex(v->hdrGy) );
    double r = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) ), ux = (v->xlr-v->xll)/r, uy = (v->ylr-v->yll)/r;
    int cx = (int)lrint( ( (gx-v->xll)*ux + (gy-v->yll)*uy )/v->dx ), cy = (int)lrint( ( -(gx-v->xll)*uy + (gy-v->yll)*ux )/v->dy );
    if( v->winx > 0 ) { nxw = std::min( v->winx, v->nx ); wx0 = std::max( 0, std::min( v->nx - nxw, cx - nxw/2 ) ); }
    if( v->winy > 0 ) { nyw = std::min( v->winy, v->ny ); wy0 = std::max( 0, std::min( v->ny - nyw, cy - nyw/2 ) ); }
  }
  int nxp = fac235( nxw + 2*v->pad ), nyp = (nyw > 1) ? fac235( nyw + 2*v->pad ) : 1;
  int ix0 = (nxp - nxw)/2 + 1, iy0 = (nyp > 1) ? (nyp - nyw)/2 + 1 : 1;
  float dt = 0.001f*v->sr;
  int nt1 = fac235( v->nt + (int)ceil( v->tpad/dt ) );
  int nt2 = nt1/2 + 1;
  int nl = std::max( (int)(2.0f*dt*nt2*v->frq1) + 1, 2 ), nh = std::min( nt2, (int)(2.0f*dt*nt2*v->frq2) + 1 );
  int nws = nh - nl + 1, nxy = nxp*nyp;
  if( nws < 1 ) writer->error("No frequencies between FRQ1 and FRQ2");

  // water bottom on the padded grid (edges repeated)
  std::vector<float> zwb( nxy );
  for( int jy = 0; jy < nyp; jy++ ) for( int jx = 0; jx < nxp; jx++ ) {
    int ix = std::max( 0, std::min( nxw-1, jx - (ix0-1) ) ) + wx0, iy = std::max( 0, std::min( nyw-1, jy - (iy0-1) ) ) + wy0;
    zwb[(size_t)jy*nxp + jx] = v->wbMap[(size_t)iy*v->nx + ix];
  }
  // window traces
  std::vector<float> d( (size_t)v->nt*nxw*nyw );
  for( int iy = 0; iy < nyw; iy++ ) for( int ix = 0; ix < nxw; ix++ )
    memcpy( &d[((size_t)iy*nxw + ix)*v->nt], traceGather->trace( (wy0+iy)*v->nx + wx0+ix )->getTraceSamples(), v->nt*sizeof(float) );
  int nwk = std::max( 6*nxy, std::max( 8*nt1, 70*std::max(nxp,nyp) ) ) + 64;
  std::vector<float> yf( 2*(size_t)nxy*nws ), wk( (size_t)nwk*v->nthr );
  int info[4] = {0,0,0,0};
  float fdx = (float)v->dx, fdy = (float)v->dy;
  spkpf_( &d[0], &v->nt, &nxw, &nyw, &ix0, &iy0, &nxp, &nyp, &nt1, &nl, &nh, &dt, &fdx, &fdy,
          &zwb[0], &v->vw, &v->ddz, &v->itzr, &v->refl, &v->lbx1, &v->lbx2, &yf[0], &wk[0], &nwk, &v->nthr, info );
  // output: predicted multiple in the window, zero outside
  for( int k = 0; k < ntr; k++ ) memset( traceGather->trace(k)->getTraceSamples(), 0, v->nt*sizeof(float) );
  for( int iy = 0; iy < nyw; iy++ ) for( int ix = 0; ix < nxw; ix++ )
    memcpy( traceGather->trace( (wy0+iy)*v->nx + wx0+ix )->getTraceSamples(), &d[((size_t)iy*nxw + ix)*v->nt], v->nt*sizeof(float) );
  writer->line("  Ensemble %d: window x %d-%d y %d-%d of %d x %d;  FFT grid %d x %d, NT1 %d, frequencies %d-%d (%d);  "
               "water bottom %d-%d m, %d large + %d small steps;  %.0f MB",
               v->iens, wx0+1, wx0+nxw, wy0+1, wy0+nyw, v->nx, v->ny, nxp, nyp, nt1, nl, nh, nws, info[2], info[3], info[0], info[1],
               4.0*(yf.size() + wk.size() + d.size())/1.0e6);
}

//********************************************************************************
void params_mod_spk_primefree_( csParamDef* pdef ) {
  pdef->setModule( "SPK_PRIMEFREE", "Wave-equation prediction of the water-bottom multiple of OBN node gathers (SEISPAK primefree3)",
                   "Input: one node gather per ensemble (ENS_DEFINE), on the regular shot grid of SPK_SHOTBIN (NX x NY traces, x fastest). "
                   "The gather is continued down to the water bottom in water velocity (3D phase shift, one frequency per thread), "
                   "reflected with -R and continued back up: the output is the predicted multiple only, to be subtracted with SPK_LSQMATCH. "
                   "Mute the direct arrival before this module when the input is the down-going field." );
  pdef->addParam( "nx", "Grid of the input gathers: bins in x (as SPK_SHOTBIN NX)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "NX" );
  pdef->addParam( "ny", "Grid of the input gathers: bins in y (as SPK_SHOTBIN NY)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "NY" );
  pdef->addParam( "dx", "Bin size in x [m]", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "DX" );
  pdef->addParam( "dy", "Bin size in y [m] (default DX)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "DY" );
  pdef->addParam( "xll", "Grid: x of the lower left corner (as SPK_SHOTBIN)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "XLL" );
  pdef->addParam( "yll", "Grid: y of the lower left corner", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "YLL" );
  pdef->addParam( "xlr", "Grid: x of a point along the x axis", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "XLR" );
  pdef->addParam( "ylr", "Grid: y of a point along the x axis", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "YLR" );
  pdef->addParam( "vel_file", "SEISPAK ONL velocity model (one trace per DPN, one record per line): the water bottom is its first sample with v >= WB_VEL", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "File name" );
  pdef->addParam( "vel_grid", "Grid of the velocity model, if different from the data grid: XLL YLL XLR YLR DX DY", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "XLL" );
  pdef->addValue( "", VALTYPE_NUMBER, "YLL" );
  pdef->addValue( "", VALTYPE_NUMBER, "XLR" );
  pdef->addValue( "", VALTYPE_NUMBER, "YLR" );
  pdef->addValue( "", VALTYPE_NUMBER, "DX" );
  pdef->addValue( "", VALTYPE_NUMBER, "DY" );
  pdef->addParam( "wb_vel", "Velocity that marks the water bottom in the model [m/s] (default VWATER + 20)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "m/s" );
  pdef->addParam( "wb_shift", "Shift added to the water-bottom depth of the model [m]", NUM_VALUES_FIXED );
  pdef->addValue( "0", VALTYPE_NUMBER, "m" );
  pdef->addParam( "vwater", "Water velocity [m/s]", NUM_VALUES_FIXED );
  pdef->addValue( "1500", VALTYPE_NUMBER, "m/s" );
  pdef->addParam( "frq1", "Low frequency [Hz]", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "Hz" );
  pdef->addParam( "frq2", "High frequency [Hz]", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "Hz" );
  pdef->addParam( "refl", "Water-bottom reflection coefficient R (applied as -R; SPK_LSQMATCH fits the amplitude)", NUM_VALUES_FIXED );
  pdef->addValue( "1", VALTYPE_NUMBER, "R" );
  pdef->addParam( "ddz", "Small continuation step across the water-bottom depth range [m] (DDZ)", NUM_VALUES_FIXED );
  pdef->addValue( "5", VALTYPE_NUMBER, "m" );
  pdef->addParam( "itzr", "Large step = ITZR*DDZ, down to the shallowest water bottom", NUM_VALUES_FIXED );
  pdef->addValue( "10", VALTYPE_NUMBER, "ITZR" );
  pdef->addParam( "pad", "Zero traces added on each side of the grid (FFT wrap-around)", NUM_VALUES_FIXED );
  pdef->addValue( "30", VALTYPE_NUMBER, "Traces" );
  pdef->addParam( "tpad", "Zero time added at the end of the record [s] (default 2*max water depth/VWATER + 0.5)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "s" );
  pdef->addParam( "window", "Process only WIN_NX x WIN_NY bins around the node (0 0: whole grid); outside it the output is zero", NUM_VALUES_FIXED,
                  "Ex. offsets up to 6000 m, DX 30, DY 37.5: window 400 320" );
  pdef->addValue( "0", VALTYPE_NUMBER, "WIN_NX" );
  pdef->addValue( "0", VALTYPE_NUMBER, "WIN_NY" );
  pdef->addParam( "hdr_node", "Node x and y headers (centre of the window)", NUM_VALUES_FIXED );
  pdef->addValue( "rec_x", VALTYPE_STRING, "Node x" );
  pdef->addValue( "rec_y", VALTYPE_STRING, "Node y" );
  pdef->addParam( "threads", "Number of CPU threads (OpenMP, frequencies in parallel)", NUM_VALUES_FIXED,
                  "Default 0: OMP_NUM_THREADS if set, else all cores. Same result for any number of threads" );
  pdef->addValue( "0", VALTYPE_NUMBER, "Threads" );
}

bool start_exec_mod_spk_primefree_( csExecPhaseEnv* env, csLogWriter* writer ) { return true; }
void cleanup_mod_spk_primefree_( csExecPhaseEnv* env, csLogWriter* writer ) {
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  delete v; v = NULL;
}
extern "C" void _params_mod_spk_primefree_( csParamDef* pdef ) { params_mod_spk_primefree_( pdef ); }
extern "C" void _init_mod_spk_primefree_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer ) { init_mod_spk_primefree_( param, env, writer ); }
extern "C" bool _start_exec_mod_spk_primefree_( csExecPhaseEnv* env, csLogWriter* writer ) { return start_exec_mod_spk_primefree_( env, writer ); }
extern "C" void _exec_mod_spk_primefree_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer ) {
  exec_mod_spk_primefree_( traceGather, port, numTrcToKeep, env, writer );
}
extern "C" void _cleanup_mod_spk_primefree_( csExecPhaseEnv* env, csLogWriter* writer ) { cleanup_mod_spk_primefree_( env, writer ); }
