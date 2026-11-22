c     SPK_PRIMEFREE: previsao da multipla do fundo do mar por equacao
c     da onda, do programa SEISPAK primefree3 (D. Sukup). Um registro
c     (CRG regular, receptores = tiros na superficie) e levado para a
c     frequencia; cada frequencia e continuada da superficie ate o fundo
c     do mar em velocidade constante (agua), o campo e guardado em cada
c     ponto ao passar pelo fundo, e o campo guardado, vezes -R, e
c     injetado de volta e continuado para cima ate a superficie: o
c     resultado e so a multipla (perna extra superficie->fundo->
c     superficie). Mesmos passos do primefree3: passos grandes
c     (ITZR*DDZ) ate o fundo minimo, passos DDZ na faixa do fundo, com
c     estatico (zwb-z)/(v*dt) dentro do passo; borda absorvente (bndry)
c     30 tracos nos passos grandes e 20 nos pequenos; SGN = -1 (atraso)
c     na descida e na subida.
c
c     SEASEIS: no original os planos de frequencia iam e voltavam de
c     arquivos (WSCR1, WINF, MULT) e todas as frequencias andavam juntas
c     em cada passo (vshift1/sgivshift1). Aqui cada frequencia e
c     continuada inteira por uma thread (OpenMP no laco de frequencias),
c     com as rotinas thread-safe do SPK_3DBCPMIG (offtl2d, odwnn, offtc,
c     obndry); o deslocamento vertical (vshift1) e aplicado como fase
c     exp(i*sgn*w*shft) na propria frequencia. Mesma conta.
c
      SUBROUTINE SPKPFTHR(N)
c     numero de threads OpenMP (N <= 0: OMP_NUM_THREADS ou todos os
c     nucleos); devolve em N o numero usado
!$    INTEGER omp_get_max_threads
!$    if(n .gt. 0)call omp_set_num_threads(n)
      n=1
!$    n=omp_get_max_threads()
      return
      end
c
      SUBROUTINE SPKPF(D,NT,NXW,NYW,IX0,IY0,NX,NY,NT1,NL,NH,DT,DX,DY,
     *  ZWB,VW,DDZ,ITZR,REFL,LBX1,LBX2,YF,WK,NWK,NTHR,INFO)
c     D(NT,NXW*NYW)  entrada: tracos do registro na janela (x mais
c                    rapido); saida: a multipla prevista
c     IX0,IY0        posicao da janela na grade com borda (NX x NY)
c     NT1            tamanho da FFT no tempo (com folga para o atraso)
c     NL,NH          amostras de frequencia processadas (1 = DC)
c     ZWB(NX*NY)     profundidade do fundo do mar em cada ponto (m)
c     VW, DDZ, ITZR  velocidade da agua, passo pequeno, passo grande =
c                    ITZR*DDZ
c     REFL           coeficiente de reflexao do fundo (aplicado -REFL)
c     LBX1, LBX2     tracos da borda absorvente nos passos grandes e
c                    pequenos (primefree3: 30 e 20)
c     YF             complexo NX*NY*(NH-NL+1): planos de frequencia
c     WK             trabalho real, NWK por thread, NTHR threads
c     INFO(4)        saida: NZ1 passos grandes, NZ2 passos pequenos,
c                    zmin, zmax (m)
      INTEGER NT,NXW,NYW,IX0,IY0,NX,NY,NT1,NL,NH,ITZR,LBX1,LBX2,NWK
      INTEGER NTHR,INFO(*)
      REAL D(NT,*),ZWB(*),WK(NWK,*)
      COMPLEX YF(NX*NY,*)
!$    INTEGER omp_get_thread_num
      nxy=nx*ny
      nws=nh-nl+1
      delw=2.*3.1415927/nt1
      dz1=itzr*ddz
c   ***   faixa do fundo do mar (getwb)
      zmin=1.e30
      zmax=0.
      do j=1,nxy
         zmin=amin1(zmin,zwb(j))
         zmax=amax1(zmax,zwb(j))
      end do
      nz1=max0(int(zmin/dz1)-1,0)
      nzmax=int(zmax/ddz)+1
      nz2=nzmax-nz1*itzr+1
      info(1)=nz1
      info(2)=nz2
      info(3)=nint(zmin)
      info(4)=nint(zmax)
c   ***   tempo -> frequencia, traco a traco (fator 2/nt1 como no
c   ***   primefree3: so as frequencias positivas)
      do j=1,nws
         do k=1,nxy
            yf(k,j)=(0.,0.)
         end do
      end do
!$omp parallel do default(shared) private(k,ix,iy,ith)
!$omp& schedule(dynamic,16)
      do k=1,nxw*nyw
         ith=1
!$       ith=omp_get_thread_num()+1
         ix=mod(k-1,nxw)+1
         iy=(k-1)/nxw+1
         call pftfwd(d(1,k),nt,nt1,nl,nh,yf,nxy,
     *        (iy0+iy-2)*nx+ix0+ix-1,wk(1,ith))
      end do
!$omp end parallel do
c   ***   continuacao, uma frequencia por thread
!$omp parallel do default(shared) private(j,ith,w)
!$omp& schedule(dynamic,1)
      do j=1,nws
         ith=1
!$       ith=omp_get_thread_num()+1
         w=(nl+j-2)*delw
         call pfone(yf(1,j),nx,ny,w,dt,dx,dy,zwb,vw,ddz,dz1,nz1,nz2,
     *        refl,lbx1,lbx2,wk(1,ith),wk(1+2*nxy,ith),wk(1+4*nxy,ith))
      end do
!$omp end parallel do
c   ***   frequencia -> tempo
!$omp parallel do default(shared) private(k,ix,iy,ith)
!$omp& schedule(dynamic,16)
      do k=1,nxw*nyw
         ith=1
!$       ith=omp_get_thread_num()+1
         ix=mod(k-1,nxw)+1
         iy=(k-1)/nxw+1
         call pftinv(d(1,k),nt,nt1,nl,nh,yf,nxy,
     *        (iy0+iy-2)*nx+ix0+ix-1,wk(1,ith))
      end do
!$omp end parallel do
      return
      end
c
      subroutine pftfwd(d,nt,nt1,nl,nh,yf,nxy,ixy,wk)
      real d(*),wk(*)
      complex yf(nxy,*)
      do i=1,2*nt1
         wk(i)=0.
      end do
      amax=0.
      do i=1,nt
         wk(2*i-1)=d(i)
         amax=amax1(amax,abs(d(i)))
      end do
      if(amax .eq. 0.)return
      call offtc(wk,wk(1+2*nt1),2,2*nt1,nt1,1,-1)
      fac=2./nt1
      do j=nl,nh
         yf(ixy,j-nl+1)=fac*cmplx(wk(2*j-1),wk(2*j))
      end do
      return
      end
c
      subroutine pftinv(d,nt,nt1,nl,nh,yf,nxy,ixy,wk)
      real d(*),wk(*)
      complex yf(nxy,*)
      do i=1,2*nt1
         wk(i)=0.
      end do
      do j=nl,nh
         wk(2*j-1)=real(yf(ixy,j-nl+1))
         wk(2*j)=aimag(yf(ixy,j-nl+1))
      end do
      call offtc(wk,wk(1+2*nt1),2,2*nt1,nt1,1,+1)
      do i=1,nt
         d(i)=wk(2*i-1)
      end do
      return
      end
c
      subroutine pfone(y,nx,ny,w,dt,dx,dy,zwb,vw,ddz,dz1,nz1,nz2,refl,
     *  lbx1,lbx2,c,b,a)
c   ***   uma frequencia: desce ate o fundo guardando o campo em cada
c   ***   ponto ao passar pelo fundo, depois sobe injetando -refl vezes
c   ***   o campo guardado (primefree3, laco 1000)
      complex y(*),c(*),b(*)
      real zwb(*),a(*)
      nxy=nx*ny
      sgn=-1.
      vv=(dt/dy)**2*vw**2
      if(w .eq. 0.)then
         do k=1,nxy
            y(k)=(0.,0.)
         end do
         return
      end if
      do k=1,nxy
         c(k)=(0.,0.)
      end do
c   ***   descida, passos grandes
      shft=dz1/(vw*dt)
      do k=1,nz1
         call pfstep(y,b,a,nx,ny,dx,dy,dt,w,shft,vv,sgn,lbx1)
      end do
c   ***   descida, passos pequenos, guardando o campo no fundo
      shft=ddz/(vw*dt)
      do kk=1,nz2
         zz=(nz1+0.)*dz1+(kk-1)*ddz
         do k=1,nxy
            if(zz .le. zwb(k) .and. zwb(k) .lt. zz+ddz)then
               xs=sgn*w*(zwb(k)-zz)/(vw*dt)
               c(k)=y(k)*cmplx(cos(xs),sin(xs))
            end if
         end do
         call pfstep(y,b,a,nx,ny,dx,dy,dt,w,shft,vv,sgn,lbx2)
      end do
c   ***   subida, passos pequenos, injetando -refl*campo guardado
      do k=1,nxy
         y(k)=(0.,0.)
      end do
      do kk=nz2,1,-1
         call pfstep(y,b,a,nx,ny,dx,dy,dt,w,shft,vv,sgn,lbx2)
         zz=(nz1+0.)*dz1+(kk-1)*ddz
         do k=1,nxy
            if(zz .le. zwb(k) .and. zwb(k) .lt. zz+ddz)then
               xs=sgn*w*(zwb(k)-zz)/(vw*dt)
               y(k)=y(k)-refl*c(k)*cmplx(cos(xs),sin(xs))
            end if
         end do
      end do
c   ***   subida, passos grandes ate a superficie
      shft=dz1/(vw*dt)
      do k=1,nz1
         call pfstep(y,b,a,nx,ny,dx,dy,dt,w,shft,vv,sgn,lbx1)
      end do
      return
      end
c
      subroutine pfstep(y,b,a,nx,ny,dx,dy,dt,w,shft,vv,sgn,lb)
c   ***   um passo de continuacao em velocidade constante (xxmvphs2d
c   ***   com nvels = 1, seguido do vshift1) e a borda absorvente
      complex y(*),b(*)
      real a(*)
      nxy=nx*ny
      call offtl2d(y,b,nx,ny,+1)
      call odwnn(y,nx,ny,dx,dy,w,shft,vv,sgn)
      call offtl2d(y,b,nx,ny,-1)
      xs=sgn*w*shft
      er=cos(xs)
      ei=sin(xs)
      do k=1,nxy
         y(k)=y(k)*cmplx(er,ei)
      end do
      lby=lb
      if(ny .le. 2*lb)lby=0
      call obndry(y,nx,ny,lb,lby)
      return
      end
