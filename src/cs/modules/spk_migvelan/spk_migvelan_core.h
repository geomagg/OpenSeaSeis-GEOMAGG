/* Copyright (c) 2026 M. A. Gallotti Guimaraes (COPPE-UFRJ).      */
/* Distributed under the OpenSeaSeis license (see LICENSE).       */
/* SPK_MIGVELAN: rotinas sem dependencia do SeaSeis (testaveis fora dele):
 *   - ONL SEISPAK de velocidade: leitura (NBYTE 2/4) e escrita (NBYTE 4)
 *   - SEG-Y IEEE pequeno (paineis tau, vfix, vavg, imagens)
 *   - pick_panel (vatools.py, com o filtro de borda)
 *   - atualizacao do modelo (update3d.py), com zona acima do topo do sal,
 *     abaixo da base do sal, ou as duas
 */
#ifndef SPK_MIGVELAN_CORE_H
#define SPK_MIGVELAN_CORE_H

#include <cstdio>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <limits>

namespace spk_migvelan {

//================================================================ ONL SEISPAK
static int const ONL_BASE = 12;
static inline float onl_getF( char const* p, bool sw ) {
  char b[4]; memcpy(b,p,4); if(sw){ char c=b[0];b[0]=b[3];b[3]=c; c=b[1];b[1]=b[2];b[2]=c; }
  float v; memcpy(&v,b,4); return v;
}
static inline int onl_getI( char const* p, bool sw ) {
  char b[4]; memcpy(b,p,4); if(sw){ char c=b[0];b[0]=b[3];b[3]=c; c=b[1];b[1]=b[2];b[2]=c; }
  int v; memcpy(&v,b,4); return v;
}
static inline short onl_getS( char const* p, bool sw ) {
  char b[2]; memcpy(b,p,2); if(sw){ char c=b[0];b[0]=b[1];b[1]=c; }
  short v; memcpy(&v,b,2); return v;
}
// Velocidade ONL (como readSeispak do SPK_3DBCPMIG). data: ntr tracos x nt amostras, linha a linha.
inline std::string readOnl( std::string const& fname, int* hmtOut, int* hmrOut, int* ntOut, float* smpOut,
                            std::vector<float>* data ) {
  FILE* fp = fopen( fname.c_str(), "rb" );
  if( fp == NULL ) return "cannot open file";
  std::vector<char> raw; char buf[65536]; size_t n;
  while( (n = fread(buf,1,sizeof(buf),fp)) > 0 ) raw.insert( raw.end(), buf, buf+n );
  fclose(fp);
  if( raw.size() < 200 || strncmp(&raw[0],"ICE",3) != 0 ) return "not a SEISPAK file (no 'ICE' signature)";
  char const* d = &raw[ONL_BASE];
  bool sw = false;
  int lh = onl_getI(d+4,false);
  if( !(lh >= 0 && lh < 10000) ) { sw = true; lh = onl_getI(d+4,true); }
  int ifw0 = onl_getI(d,sw), nt = onl_getI(d+8,sw), nbyte = onl_getI(d+32,sw);
  float smp = onl_getF(d+12,sw), hmt = onl_getF(d+16,sw), hmr = onl_getF(d+20,sw);
  if( nbyte == 0 ) nbyte = 4;
  int ihmt = (int)(hmt+0.5f), ihmr = (int)(hmr+0.5f);
  int ntr = ihmt*ihmr;
  if( nt <= 0 || ntr <= 0 || ifw0 < 21 ) return "implausible header directory";
  long long rec;
  if( nbyte == 4 ) rec = 4LL*(lh+nt);
  else if( nbyte == 2 ) rec = 4LL*(lh + nt/2 + ((nt%2==0)?1:2));
  else return "only NBYTE 2 and 4 supported for velocity files";
  long long first = ONL_BASE + 4LL*(ifw0-1);
  if( first + rec*ntr > (long long)raw.size() ) return "file truncated";
  data->assign( (size_t)ntr*nt, 0.0f );
  for( int k = 0; k < ntr; k++ ) {
    char const* p = &raw[first + rec*k] + 4*lh;
    float* out = &(*data)[(size_t)k*nt];
    if( nbyte == 4 ) { for( int i = 0; i < nt; i++ ) out[i] = onl_getF(p+4*i,sw); }
    else {
      float fac = onl_getF(p,sw);
      char const* s = p + 4 + ((nt%2) ? 2 : 0);
      for( int i = 0; i < nt; i++ ) out[i] = (fac > 1e-30f) ? onl_getS(s+2*i,sw)/fac : 0.0f;
    }
  }
  *hmtOut = ihmt; *hmrOut = ihmr; *ntOut = nt; *smpOut = smp;
  return "";
}
static inline void putLI( char* p, int v )   { memcpy( p, &v, 4 ); }     // little endian (x86)
static inline void putLF( char* p, float v ) { memcpy( p, &v, 4 ); }
// Escrita como vatools.wr_onl: NBYTE 4, LH 0, IFW0 23; V (hmt*hmr, nz) linha a linha
inline bool writeOnl( std::string const& fname, std::vector<float> const& V, int hmt, int hmr, int nz, float dz ) {
  int const ifw0 = 23;
  std::vector<char> w( 4*(ifw0-1), 0 );
  for( int k = 0; k < ifw0-1; k++ ) putLI( &w[4*k], 999 );
  putLI( &w[0], ifw0 ); putLI( &w[4], 0 ); putLI( &w[8], nz );
  putLF( &w[12], dz ); putLF( &w[16], (float)hmt ); putLF( &w[20], (float)hmr );
  putLI( &w[32], 4 ); memcpy( &w[80], "END ", 4 ); putLI( &w[4*(ifw0-2)], ifw0 );
  FILE* fp = fopen( fname.c_str(), "wb" );
  if( fp == NULL ) return false;
  char head[12]; memcpy( head, "ICEp", 4 ); putLI( head+4, 1024 ); putLI( head+8, 0 );
  fwrite( head, 1, 12, fp ); fwrite( &w[0], 1, w.size(), fp );
  fwrite( &V[0], sizeof(float), (size_t)hmt*hmr*nz, fp );
  fclose( fp );
  return true;
}

//================================================================ SEG-Y IEEE (como no SPK_3DBCPMIG)
static void putBI( unsigned char* p, int v ) { p[0]=(v>>24)&255; p[1]=(v>>16)&255; p[2]=(v>>8)&255; p[3]=v&255; }
static void putBS( unsigned char* p, int v ) { p[0]=(v>>8)&255; p[1]=v&255; }
struct SegyOut {
  FILE* fp; int ns; int count;
  SegyOut() : fp(NULL), ns(0), count(0) {}
  bool open( std::string const& fn, int nsamp, int sampleUs, char const* text ) {
    fp = fopen( fn.c_str(), "wb" ); ns = nsamp; count = 0;
    if( fp == NULL ) return false;
    unsigned char ebc[3200]; memset( ebc, 0x40, 3200 );
    static unsigned char const a2e[128] = {
      0x00,0x01,0x02,0x03,0x37,0x2D,0x2E,0x2F,0x16,0x05,0x25,0x0B,0x0C,0x0D,0x0E,0x0F,0x10,0x11,0x12,0x13,0x3C,0x3D,0x32,0x26,
      0x18,0x19,0x3F,0x27,0x1C,0x1D,0x1E,0x1F,0x40,0x5A,0x7F,0x7B,0x5B,0x6C,0x50,0x7D,0x4D,0x5D,0x5C,0x4E,0x6B,0x60,0x4B,0x61,
      0xF0,0xF1,0xF2,0xF3,0xF4,0xF5,0xF6,0xF7,0xF8,0xF9,0x7A,0x5E,0x4C,0x7E,0x6E,0x6F,0x7C,0xC1,0xC2,0xC3,0xC4,0xC5,0xC6,0xC7,
      0xC8,0xC9,0xD1,0xD2,0xD3,0xD4,0xD5,0xD6,0xD7,0xD8,0xD9,0xE2,0xE3,0xE4,0xE5,0xE6,0xE7,0xE8,0xE9,0xAD,0xE0,0xBD,0x5F,0x6D,
      0x79,0x81,0x82,0x83,0x84,0x85,0x86,0x87,0x88,0x89,0x91,0x92,0x93,0x94,0x95,0x96,0x97,0x98,0x99,0xA2,0xA3,0xA4,0xA5,0xA6,
      0xA7,0xA8,0xA9,0xC0,0x4F,0xD0,0xA1,0x07 };
    for( int i = 0; text[i] != 0 && i < 3200; i++ ) ebc[i] = a2e[ (unsigned char)text[i] & 127 ];
    fwrite( ebc, 1, 3200, fp );
    unsigned char bh[400]; memset( bh, 0, 400 );
    putBI( bh, 1 ); putBS( bh+16, sampleUs ); putBS( bh+20, nsamp ); putBS( bh+24, 5 ); putBS( bh+54, 1 );
    putBS( bh+300, 0x0100 ); putBS( bh+302, 1 );
    fwrite( bh, 1, 400, fp );
    return true;
  }
  void trace( float const* d, int sampleUs, int fldr, int trc, int key, int iline, int xline, double x, double y ) {
    unsigned char th[240]; memset( th, 0, 240 );
    count++;
    putBI( th, count ); putBI( th+4, count ); putBI( th+8, fldr ); putBI( th+12, trc ); putBI( th+20, fldr );
    putBS( th+28, 1 ); putBI( th+36, key ); putBS( th+70, -100 );
    putBS( th+114, ns ); putBS( th+116, sampleUs );
    putBI( th+180, (int)lrint(x*100.0) ); putBI( th+184, (int)lrint(y*100.0) ); putBI( th+188, iline ); putBI( th+192, xline );
    fwrite( th, 1, 240, fp );
    std::vector<unsigned char> b( 4*ns );
    for( int i = 0; i < ns; i++ ) { unsigned int u; memcpy( &u, &d[i], 4 ); putBI( &b[4*i], (int)u ); }
    fwrite( &b[0], 1, b.size(), fp );
  }
  void close() { if( fp != NULL ) fclose( fp ); fp = NULL; }
};

//================================================================ picks (vatools.pick_panel)
struct Pick { double t, v, g; int j; };
// P: ntr tracos (velocidades ou desvios tau) x nt amostras, traco a traco. sr [ms].
// Maximos depois de AGC em T; ignora o maximo nas 'edge' colunas da borda do painel e os
// tempos em que menos de 'valid' do painel tem dado (triangulo vazio).
inline std::vector<Pick> pickPanel( float const* P, int ntr, int nt, double sr, double vmin, double vmax,
                                    double tmin, double tmax, double thr = 0.3, double win = 600.,
                                    int edge = 2, double valid = 0.8 ) {
  std::vector<Pick> L;
  if( ntr < 2 || nt < 4 ) return L;
  double dv = (vmax - vmin)/(ntr - 1);
  std::vector<double> E( nt, 0.0 );
  for( int i = 0; i < nt; i++ ) {
    double m = 0.0;
    for( int j = 0; j < ntr; j++ ) m = std::max( m, (double)fabs( P[(size_t)j*nt + i] ) );
    E[i] = (float)m;
  }
  int i0 = (int)( tmin/sr ), i1 = std::min( nt - 2, (int)( tmax/sr ) );
  if( i0 < 0 ) i0 = 0;
  for( int i = 0; i < std::min( i0, nt ); i++ ) E[i] = 0.0;
  for( int i = std::max( i1, 0 ); i < nt; i++ ) E[i] = 0.0;
  int w = std::max( 1, (int)( win/sr ) ), lft = w/2, rgt = w - lft - 1;   // scipy maximum_filter1d (size w)
  std::vector<double> G( nt, 0.0 );
  for( int i = 0; i < nt; i++ ) {
    double m = 0.0;
    for( int k = std::max( 0, i - lft ); k <= std::min( nt-1, i + rgt ); k++ ) m = std::max( m, E[k] );
    G[i] = E[i]/( m + 1e-30 );
  }
  int h = std::max( 1, (int)( 30./sr ) );
  for( int i = std::max( 2, i0 ); i < i1; i++ ) {
    if( !( G[i] > thr ) ) continue;
    double m = 0.0;
    for( int k = std::max( 0, i - h ); k < std::min( nt, i + h ); k++ ) m = std::max( m, E[k] );
    if( E[i] != m ) continue;
    int jm = 0; double am = -1.0; int nz = 0;
    for( int j = 0; j < ntr; j++ ) {
      double a = fabs( P[(size_t)j*nt + i] );
      if( a > am ) { am = a; jm = j; }
      if( P[(size_t)j*nt + i] != 0.0f ) nz++;
    }
    if( jm < edge || jm > ntr - 1 - edge ) continue;
    if( (double)nz/ntr < valid ) continue;
    Pick p; p.t = i*sr; p.v = vmin + jm*dv; p.g = G[i]; p.j = jm;
    L.push_back( p );
  }
  return L;
}

//================================================================ atualizacao do modelo (update3d.py)
enum { ZONE_ABOVE = 1, ZONE_BELOW = 2, ZONE_BOTH = 3 };
struct UpdatePar {
  double vw, vsedmax, tmax, vmin, vmax, tminWb, damp, vsalt, gap, rmax, taper, maxdist;
  int lmed, stepx, stepy, zone, edge; double valid;
  std::vector<int> xs, ys; int fxStep, fyStep;
  std::vector<double> ptDist;   // distancia de cada ponto (iy*ngx+ix) ao no mais proximo; vazio = sem limite
};
struct Row { double t1, t2, v1, v2, z1, z2, vint; bool below; };
struct PointReport { int x, y; double zwb, zts, ztb; bool far; std::vector<Row> rows; };

static inline double interpU( double xq, std::vector<double> const& y, double dz ) {   // numpy.interp em grade uniforme
  int n = (int)y.size();
  double r = xq/dz;
  if( r <= 0.0 ) return y[0];
  if( r >= n-1 ) return y[n-1];
  int k = (int)r; double a = r - k;
  return (1.0-a)*y[k] + a*y[k+1];
}

// Vold: hmt*hmr colunas x nz (dz). vfix: npt paineis (ntr x nt, sr ms), na ordem iy*ngx+ix.
// Vnew sai com a correcao; rep com os picks de cada ponto.
inline int updateModel( UpdatePar const& P, std::vector<float> const& Vold, int hmt, int hmr, int nz, double dz,
                        std::vector<float> const& vfix, int ntr, int nt, double sr,
                        std::vector<float>* Vnew, std::vector<PointReport>* rep ) {
  int ngx = (int)P.xs.size(), ngy = (int)P.ys.size(), npt = ngx*ngy;
  int ncol = hmt*hmr;
  double const INF = std::numeric_limits<double>::infinity();
  std::vector<double> wb( ncol ), ts( ncol ), tb( ncol );
  for( int c = 0; c < ncol; c++ ) {
    float const* v = &Vold[(size_t)c*nz];
    int iw = 0; while( iw < nz && !( v[iw] > P.vw + 20.0 ) ) iw++; if( iw == nz ) iw = 0;
    wb[c] = iw*dz;
    int is = 0; while( is < nz && !( v[is] >= P.vsalt ) ) is++;
    if( is < nz ) {
      ts[c] = is*dz;
      int ib = is; while( ib < nz && v[ib] >= P.vsalt ) ib++;
      tb[c] = ( ib < nz ) ? ib*dz : INF;
    }
    else { ts[c] = INF; tb[c] = INF; }
  }
  std::vector<double> zeta( nz ); for( int i = 0; i < nz; i++ ) zeta[i] = i*dz;
  std::vector<double> ratioA( (size_t)npt*nz, 1.0 ), ratioB( (size_t)npt*nz, 1.0 );   // acima do topo / abaixo da base
  std::vector<bool> isNan( npt, false );
  rep->clear();
  bool doAbove = ( P.zone & ZONE_ABOVE ) != 0, doBelow = ( P.zone & ZONE_BELOW ) != 0;
  for( int iy = 0; iy < ngy; iy++ ) for( int ix = 0; ix < ngx; ix++ ) {
    int p = iy*ngx + ix, xo = P.xs[ix], yo = P.ys[iy];
    int mt = std::min( hmt, (xo-1)*P.stepx + 1 ), ml = std::min( hmr, (yo-1)*P.stepy + 1 );
    int c = (ml-1)*hmt + (mt-1);
    double zb = wb[c], twb = 2000.*zb/P.vw;
    PointReport R; R.x = xo; R.y = yo; R.zwb = zb; R.zts = ts[c]; R.ztb = tb[c]; R.far = false;
    if( !P.ptDist.empty() && P.maxdist > 0 && P.ptDist[p] > P.maxdist ) {
      isNan[p] = true; R.far = true; rep->push_back( R ); continue;
    }
    float const* vc = &Vold[(size_t)c*nz];
    float const* pan = &vfix[(size_t)p*ntr*nt];
    std::vector<double> colv( nz ); for( int i = 0; i < nz; i++ ) colv[i] = vc[i];
    std::vector<double> colOld( nz ), col( nz ), colB( nz );
    for( int i = 0; i < nz; i++ ) colOld[i] = interpU( zeta[i] + zb, colv, dz );
    col = colOld; colB = colOld;
    // tempo duplo vertical ate a profundidade z (soma de dz/v, como o update3d.py)
    if( doAbove ) {
      double tlim = P.tmax;
      if( ts[c] < INF ) {
        int k = (int)( ts[c]/dz ); double tt = 0.0;
        for( int i = 0; i < k; i++ ) tt += dz/vc[i];
        tlim = std::min( P.tmax, 2000.*tt - P.gap );
      }
      std::vector<Pick> pk = pickPanel( pan, ntr, nt, sr, P.vmin, P.vmax, twb + P.tminWb, tlim, 0.3, 600., P.edge, 0.0 );   // paineis em velocidade: sem o teste de painel vazio
      std::sort( pk.begin(), pk.end(), []( Pick const& a, Pick const& b ){ return a.t < b.t; } );
      double t1 = twb, v1 = P.vw; std::vector<Row> rows;
      for( size_t q = 0; q < pk.size(); q++ ) {
        double t = pk[q].t, v = pk[q].v;
        if( t - t1 < 100. ) continue;
        double vi = ( v*t - v1*t1 )/( t - t1 );
        if( vi < P.vw - 50. || vi > P.vsedmax ) continue;
        Row r; r.t1 = t1; r.t2 = t; r.v1 = v1; r.v2 = v; r.z1 = v1*t1/2000.; r.z2 = v*t/2000.; r.vint = vi; r.below = false;
        rows.push_back( r ); t1 = t; v1 = v;
      }
      if( !rows.empty() ) {
        double zl = std::min( rows.back().z2, ts[c] ) - zb;
        for( size_t q = 0; q < rows.size(); q++ )
          for( int i = 0; i < nz; i++ ) if( zeta[i] >= rows[q].z1 - zb && zeta[i] < rows[q].z2 - zb ) col[i] = rows[q].vint;
        for( int i = 0; i < nz; i++ ) if( zeta[i] >= zl ) col[i] = colOld[i];
      }
      R.rows.insert( R.rows.end(), rows.begin(), rows.end() );
    }
    if( doBelow && ts[c] < INF && tb[c] < INF ) {
      int kb = (int)( tb[c]/dz ); double tt = 0.0;
      for( int i = 0; i < kb; i++ ) tt += dz/vc[i];
      double tbs = 2000.*tt;
      std::vector<Pick> pk = pickPanel( pan, ntr, nt, sr, P.vmin, P.vmax, tbs + P.gap, P.tmax, 0.3, 600., P.edge, 0.0 );   // paineis em velocidade: sem o teste de painel vazio
      std::sort( pk.begin(), pk.end(), []( Pick const& a, Pick const& b ){ return a.t < b.t; } );
      std::vector<Row> rows; bool have = false; double t1 = 0, v1 = 0;
      for( size_t q = 0; q < pk.size(); q++ ) {
        double t = pk[q].t, v = pk[q].v;
        if( !have ) { t1 = t; v1 = v; have = true; continue; }       // 1o pick abaixo da base: so referencia
        if( t - t1 < 100. ) continue;
        double vi = ( v*t - v1*t1 )/( t - t1 );
        if( vi < P.vw - 50. || vi > P.vsedmax ) continue;
        Row r; r.t1 = t1; r.t2 = t; r.v1 = v1; r.v2 = v; r.z1 = v1*t1/2000.; r.z2 = v*t/2000.; r.vint = vi; r.below = true;
        rows.push_back( r ); t1 = t; v1 = v;
      }
      for( size_t q = 0; q < rows.size(); q++ ) {
        double za = std::max( rows[q].z1, tb[c] ) - zb, zbb = rows[q].z2 - zb;
        for( int i = 0; i < nz; i++ ) if( zeta[i] >= za && zeta[i] < zbb ) colB[i] = rows[q].vint;
      }
      R.rows.insert( R.rows.end(), rows.begin(), rows.end() );
    }
    for( int i = 0; i < nz; i++ ) {
      ratioA[(size_t)p*nz + i] = ( colOld[i] > 0 ) ? col[i]/colOld[i] : 1.0;
      ratioB[(size_t)p*nz + i] = ( colOld[i] > 0 ) ? colB[i]/colOld[i] : 1.0;
    }
    rep->push_back( R );
  }
  // mediana lateral LMED x LMED (so entre pontos validos), fracao DAMP, limite RMAX; cada zona separada
  for( int iz = 0; iz < 2; iz++ ) {
  std::vector<double>& ratio = ( iz == 0 ) ? ratioA : ratioB;
  if( P.lmed > 1 ) {
    int hw = P.lmed/2;
    std::vector<double> rm( ratio );
    std::vector<double> vals;
    for( int iy = 0; iy < ngy; iy++ ) for( int ix = 0; ix < ngx; ix++ ) {
      int p = iy*ngx + ix;
      if( isNan[p] ) continue;
      for( int i = 0; i < nz; i++ ) {
        vals.clear();
        for( int jy = std::max(0, iy-hw); jy <= std::min(ngy-1, iy+hw); jy++ )
          for( int jx = std::max(0, ix-hw); jx <= std::min(ngx-1, ix+hw); jx++ )
            if( !isNan[jy*ngx+jx] ) vals.push_back( ratio[(size_t)(jy*ngx+jx)*nz + i] );
        std::sort( vals.begin(), vals.end() );
        size_t n = vals.size();
        rm[(size_t)p*nz + i] = ( n % 2 ) ? vals[n/2] : 0.5*( vals[n/2-1] + vals[n/2] );
      }
    }
    ratio.swap( rm );
  }
  for( int p = 0; p < npt; p++ ) for( int i = 0; i < nz; i++ ) {
    double& r = ratio[(size_t)p*nz + i];
    if( isNan[p] ) r = 1.0;
    r = 1.0 + P.damp*( r - 1.0 );
    if( P.rmax > 0 ) r = std::min( 1.0 + P.rmax, std::max( 1.0 - P.rmax, r ) );
  }
  }
  // interpolacao bilinear entre os pontos, rampa TAPER fora da malha, so nas zonas pedidas
  *Vnew = Vold;
  int nmod = 0;
  std::vector<double> rA( nz ), rB( nz ), nwA( nz ), nwB( nz ), colv( nz );
  for( int ml = 1; ml <= hmr; ml++ ) {
    double yo = (double)(ml-1)/P.stepy + 1.0;
    double gy = ( ngy > 1 ) ? ( yo - P.ys[0] )/std::max( P.fyStep, 1 ) : 0.0;
    double dyo = std::max( 0.0, std::max( P.ys[0] - yo, yo - P.ys[ngy-1] ) );
    if( P.taper > 0 && dyo >= P.taper ) continue;
    for( int mt = 1; mt <= hmt; mt++ ) {
      double xo = (double)(mt-1)/P.stepx + 1.0;
      double gx = ( ngx > 1 ) ? ( xo - P.xs[0] )/std::max( P.fxStep, 1 ) : 0.0;
      double dxo = std::max( 0.0, std::max( P.xs[0] - xo, xo - P.xs[ngx-1] ) );
      double w = ( P.taper > 0 ) ? std::max( 0.0, 1.0 - hypot( dxo, dyo )/P.taper ) : ( ( dxo == 0 && dyo == 0 ) ? 1.0 : 0.0 );
      if( w <= 0.0 ) continue;
      double cx = std::min( (double)(ngx-1), std::max( 0.0, gx ) ), cy = std::min( (double)(ngy-1), std::max( 0.0, gy ) );
      int x0 = (int)floor( cx ), y0 = (int)floor( cy ), x1 = std::min( x0+1, ngx-1 ), y1 = std::min( y0+1, ngy-1 );
      double ax = cx - x0, ay = cy - y0;
      for( int iz = 0; iz < 2; iz++ ) {
        std::vector<double> const& ratio = ( iz == 0 ) ? ratioA : ratioB;
        std::vector<double>& r = ( iz == 0 ) ? rA : rB;
        double const* r00 = &ratio[(size_t)(y0*ngx+x0)*nz]; double const* r01 = &ratio[(size_t)(y0*ngx+x1)*nz];
        double const* r10 = &ratio[(size_t)(y1*ngx+x0)*nz]; double const* r11 = &ratio[(size_t)(y1*ngx+x1)*nz];
        for( int i = 0; i < nz; i++ ) {
          double rr = (1-ax)*(1-ay)*r00[i] + ax*(1-ay)*r01[i] + (1-ax)*ay*r10[i] + ax*ay*r11[i];
          r[i] = 1.0 + w*( rr - 1.0 );
        }
      }
      int c = (ml-1)*hmt + (mt-1); double zb = wb[c];
      float const* vc = &Vold[(size_t)c*nz];
      for( int i = 0; i < nz; i++ ) colv[i] = vc[i];
      for( int i = 0; i < nz; i++ ) { double vo = interpU( zeta[i] + zb, colv, dz ); nwA[i] = vo*rA[i]; nwB[i] = vo*rB[i]; }
      float* out = &(*Vnew)[(size_t)c*nz];
      for( int i = 0; i < nz; i++ ) {
        double z = i*dz;
        if( doAbove && z >= zb && z < ts[c] ) out[i] = (float)interpU( z - zb, nwA, dz );
        else if( doBelow && tb[c] < INF && z >= tb[c] ) out[i] = (float)interpU( z - zb, nwB, dz );
      }
      nmod++;
    }
  }
  return nmod;
}

} // namespace spk_migvelan
#endif
