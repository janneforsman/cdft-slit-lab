      program platem
      implicit double precision (a-h,o-z)
      include 'dftpol.rdshall.inc'
      dimension dVex2s(0:maxel)
      do i = 0,maxel
      Phimm(i) = 0.d0
      fdmon(i) = 0.d0
      cdmonm(i) = 0.d0
      fdsol(i) = 0.d0
      Vexm(i) = 0.d0
      Vexs(i) = 0.d0
      dVex2s(i) = 0.d0
      ehbclam(i) = 0.d0
      enddo
      ifc = 38
      ins = 49
      isep = 45
      pi = acos(-1.d0)
      bk = 1.38066D-23
      avno = 6.02214D23
      epszero = 8.854D-12
      elch = 1.602D-19
      T = 298.d0
      epsilon = 78.3
      fourpi = 4.d0*pi
      twopi = 2.d0*pi
      fourpi = 4.d0*pi
      rtwelve = 1.d0/12.d0
      rthree = 1.d0/3.d0
      volfact = fourpi/3.d0
      rnine = 1.d0/9.d0
      rthree = 1.d0/3.d0
      rphi = fourpi*0.2d0 
      aphi = fourpi*0.5d0
      pis = pi/6.d0
      pit = pi/3.d0
      pif = pi/4.d0
      tp3 = 2.d0*pi/3.d0
      es22 = -32.d0*pi/9.d0 
      ddtol = 0.00000001d0
      delecok = 1.D-7
c     CLOSE TO THE WALLS, THE DENSITY IS ASSUMED TO BE ZERO
      open (ifc,file='density',form='formatted')    
      open (ins,file='input',form='formatted')
      open (isep,file='separation',form='formatted')      
      rewind ifc
      rewind isep
      sigma22 = 1.d0
      rewind ins
      read(ins,*) 
      read(ins,*) bdm
      read(ins,*) 
      read(ins,*) dz
      read(ins,*)     
      read(ins,*) dmm
      read(ins,*) 
      read(ins,*) kread
      read(ins,*) 
      read(ins,*) maxloop                  
      read(ins,*)           
      read(ins,*) temp
      rrT = 1.d0/temp
      read(ins,*)           
      read(ins,*) closew
      T = 1.d0/rrT
      write(*,*) 'rrT,T = ',rrT,T
      read(isep,*) h      
      q1 = sigma22
      q2 = q1*q1
      q3 = q2*q1
      q4 = q2*q2
      q10 = q4*q4*q2
      rq3 = 1.d0/q3
      write(*,*) 'q1 = ',q1
      es22mm = es22*rrT*q3
      phzmm = -(6.d0*pi/5.d0)*rrT*q2
      aphi = aphi*rrT*q2
      rphi = rphi*rrT*q2

      tdmm = 1.d0-dmm
      tdms = 1.d0-dms
      rrT = 1.d0/T
      rdz = 1.d0/dz
      twopidz = twopi*dz
      irdz = int(rdz+0.001d0)
      nfack = int(h/dz+0.01d0)
      istart = int(closew/dz+0.01d0)
      istp1 = istart+1 
      islut = int((h-closew)/dz+0.01d0)      
      ism = int(q1/dz+0.01d0)
      imitt = nfack/2
      bdt = bdm*q3
      pie = pi/8.d0
      dzpie = pie*dz

c      write(*,*) 'HS-B2 VERSION!'    
c      aex1 = -dlog(1.d0-bdt)+(tp3-1.d0)*bdt
c      exchempp = aex1+bdt/(1.d0-bdt)+(tp3-1.d0)*bdt
c      Pex = bdm*bdt/(1.d0-bdt)+(tp3-1.d0)*bdm*bdt
c      write(*,*) 'Pex = ',Pex
c      write(*,*) 'exchempp = ',exchempp
      write(*,*) 'CLAUSIUS VERSION!'
      aex1 = -dlog(1.d0-bdt)
      exchempp = aex1+bdt/(1.d0-bdt)
      Pex = bdm*bdt/(1.d0-bdt)
      write(*,*) 'Pex = ',Pex
      write(*,*) 'exchempp = ',exchempp
c      write(*,*) 'C-S VERSION!'
c      aeta = bdt*pis
c      rxsib = 1.d0/(1.d0-aeta)
c      aex1 = (rxsib*(2.d0+rxsib)-3.d0)
c      exchempp = aex1+2.d0*bdt*rxsib*rxsib*(1.d0+rxsib)*pis
c      Pex = bdm*bdt*2.*pis*rxsib*rxsib*(1.+rxsib)

      Pb = bdm+Pex+0.5d0*bdm*bdm*es22mm
      chempp = dlog(bdm)+exchempp+bdm*es22mm
      scalem = chempp

      tdmm = 1.d0-dmm
      tdms = 1.d0-dms
      rdz = 1.d0/dz
      twopidz = twopi*dz
      irdz = int(rdz+0.001d0)
      imitt = nfack/2
      pie = pi/8.d0
      dzpie = pie*dz
      write(*,*) 'bdm,bdm*sigma22**3 = ',bdm,bdm*q3
      write(*,*) 'max no. of iterations = ',maxloop
      write(*,*) 'temperature = ',T
      write(*,*) 'h,dz = ',h,dz
      write(*,*) 'h/sigma22 = ',h/sigma22
      write(*,*) 'chemical potential = ',chempp
      write(*,*) 'pressure = ',Pb
      write(*,*) 'istp1,islut = ',istp1,islut
      write(*,*) 'dmm (density mixing parameter) = ',dmm
      write(*,*) 'closew = ',closew
      if (kread.eq.0) then
      do iz = istp1,imitt
      fdmon(iz) = bdm
      enddo
      else
      do iz = istp1,imitt
      read(ifc,*) trams,fdmon(iz)
      enddo
      endif
      jz = imitt+1
      do iz = imitt+1,islut
      jz = jz-1
      fdmon(iz) = fdmon(jz)
      enddo

      itau = 58
      open (itau,file='wallpar',form='formatted')
      rewind itau
      read(itau,*) 
      read(itau,*) sigma11,sigma12
      read(itau,*) 
      read(itau,*) eps11,eps12
      read(itau,*) 
      read(itau,*) redrhow
c     note: redrhow = \rho_w*sigma11**3      
      write(*,*) 'sigma11,sigma12 = ',sigma11,sigma12
      rhow = redrhow/sigma11**3
      collamp = rrT*eps12*rhow*sigma12**3
      rljs = fourpi/45.d0      
      aljs = twopi/3.d0
      rewind 94
      z = closew-0.5d0*dz
      do iz = istp1,islut
      z = z+dz
      zw = z
      zhw = h-z
      szw3 = (sigma12/zw)**3
      szw9 = szw3*szw3*szw3
      Vexs(iz) = rljs*szw9-aljs*szw3
      szhw = sigma12/zhw
      szhw3 = szhw**3
      szhw9 = szhw3*szhw3*szhw3
      vhfact = rljs*szhw9-aljs*szhw3
      Vexs(iz) = collamp*(vhfact+Vexs(iz))
      dVex2s(iz)=collamp*(-9.d0*rljs*szhw9+3.d0*aljs*szhw3)*szhw/sigma12
      write(94,*) z,Vexs(iz),dVex2s(iz)
      enddo

      z = 0.d0
      iz = 0
      zp = z-dz
      do jz = 0,maxel
      zp = zp+dz
      iii = iabs(jz-iz)
      diffz = abs(z-zp)
      if (diffz.gt.q1) then
      diffzsq = diffz**2
      rrdiffz2 = q2/diffzsq
      rrdiffz4 = rrdiffz2**2
      rrdiffz10 = rrdiffz2*rrdiffz4**2
      phizmm = (rphi*rrdiffz10-aphi*rrdiffz4)
      else
      phizmm = phzmm
      endif
      Phimm(iii) = phizmm*dz
      enddo
      
      ddmax = 10000.
      niter = 0
 100  continue
      niter = niter+1
      CALL CDMM
c     SOME USEFUL VECTORS ARE OBTAINED IN AVEC
      CALL AVECa1
c     EVALUATION OF exp(-0.5*beta*lambda(iz)/2)=ehbclam(iz)
      CALL EBLMNEW
      if (mod(niter,100).eq.0) write(*,*) 'ddmax = ',ddmax,niter
      if (niter.gt.maxloop) then
      write(*,*) 'NITER.GT.MAXLOOP !',niter
      goto 200
      endif
      if (ddmax.lt.ddtol) goto 200

      ddmax = 0.d0
      do i = istp1,imitt
      tfdm = ehbclam(i)
c     standard Picard:
      goto 789
cc     homebrew:
      fdm = fdmon(i)
      trat = tfdm/fdm
      if (trat.gt.1.d0) then
      ttfdm = 2.d0*fdm-fdm**2/tfdm
      if (ttfdm.lt.tfdm) then
      rat = ttfdm/tfdm
      tfdm = ttfdm
      endif
      else
      ttfdm = fdm-tfdm+tfdm**2/fdm
      if (ttfdm.gt.tfdm) then
      rat = ttfdm/tfdm
      tfdm = ttfdm
      endif
      endif
 789  continue
      ddiff = dabs(tfdm-fdmon(i))/tfdm
      if (ddiff.gt.ddmax) ddmax = ddiff
      fdmon(i) = fdmon(i)*dmm+tdmm*tfdm
      enddo      
      jz = imitt+1
      do iz = imitt+1,islut
      jz = jz-1
      fdmon(iz) = fdmon(jz)
      enddo
      goto 100
 200  continue

      z = closew-0.5d0*dz
      avfdm = 0.d0
      sumFm = 0.d0
      sumFmns = 0.d0
      sumen = 0.d0
      sumexe = 0.d0
      sumide = 0.d0
      chF = 0.d0
      do iz = istp1,imitt
      z = z+dz
      fdm = fdmon(iz)
      avfdm = fdm+avfdm
      umm = 0.d0
      do jz = istp1,islut
      kkk = iabs(jz-iz)
      umm = fdmon(jz)*Phimm(kkk)+umm
      enddo
      chF = fdm*dlog(fdm/(1.d0-cdmonm(iz)*q3))-fdm+
     *fdm*cdmonm(iz)*q3*(tp3-1.d0)+
     *0.5d0*fdm*umm+fdm*(Vexs(iz)-chempp)+chF
      sumFm = fdm*(dlog(fdm)-1.d0)+fdm*(ae1(iz)+0.5d0*umm+
     *Vexs(iz)-chempp)+sumFm
      enddo
      omega = 2.d0*sumFm*dz
      chomega = 2.d0*chF*dz
      write(*,*) 'grand pot. ',omega,chomega
      write(*,*) 'gs = '
      write(*,'(1e25.14)') omega+Pb*h

      rewind ifc      
      Fs2s = 0.d0
      Psacross = 0.d0
      ads = 0.d0
      z = closew-0.5d0*dz
      do iz = istp1,islut
      z = z+dz
      if (iz.lt.(imitt+1)) then
      Psacross = fdmon(iz)*dVex2s(iz)+Psacross
      endif
      Fs2s = fdmon(iz)*dVex2s(iz)+Fs2s
      if (fdmon(iz).gt.bdm) ads = ads+fdmon(iz)-bdm
      write(ifc,*) z,fdmon(iz)
      enddo
      write(*,*)
      Psacross = -2.d0*Psacross*dz
      fp1S = fdmon(istp1)
      fn1S = fdmon(istp1+2)
      c0Skv = fdmon(istp1+1)
      c1Skv = (fp1S-fn1S)*0.5d0
      c2Skv = (fp1S+fn1S-2.d0*c0Skv)*0.5d0
C      ** EXTRAPOLATION BY USE OF QUADRATIC EXPRESSION **
      fwcsq = (c0Skv+c1Skv*1.5d0+c2Skv*2.25d0)
c      if (fwcsq.lt.0.d0) fwcsq = 0.d0
C      ** EXTRAPOLATION BY USE OF LINEAR EXPRESSION **
      fwcsl = fp1S+0.5d0*(fp1S-c0Skv)
      if (fwcsl.lt.0.d0) fwcsq = 0.d0
      write(*,*) 'solvent contact density - quad. extr. = ',fwcsq
      Fs2s = -Fs2s*dz
      Pnet = Fs2s+fwcsq-Pb
      write(*,*) 
      write(*,*)'/beta*solvation force (net, incl. contact d.) = '
      write(*,'(1e25.14)')  Pnet
      write(*,*) 
      write(*,*)'Psacross = '
      write(*,'(1e25.14)')  Psacross
      write(*,*) 
      avfdm = avfdm/real((islut+1-istp1))
      write(*,*) 'avfdm = ',avfdm
      fp1S = fdmon(imitt+1)
      fn1S = fdmon(imitt+3)
      c0Skv = fdmon(imitt+2)
      c1Skv = (fp1S-fn1S)*0.5d0
      c2Skv = (fp1S+fn1S-2.d0*c0Skv)*0.5d0
C      ** EXTRAPOLATION BY USE OF QUADRATIC EXPRESSION **
      Pidmid = (c0Skv+c1Skv*1.5d0+c2Skv*2.25d0)
      write(*,*) 'ideal part of mid plane pressure: '
      write(*,'(1e25.14)') Pidmid
      write(*,*) 
      Vpp = eps11*rrT*2.d0*pi*(redrhow/sigma11)**2*
     *((sigma11/(h+2.d0*hwdist))**8/180.d0-
     *(sigma11/(h+2.d0*hwdist))**2/6.d0)
      write(*,*) 'Vpp = '     
      write(*,'(1e25.14)') Vpp
      write(*,*) 
      write(*,*)'gs+Vpp = '
      write(*,'(1e25.14)')  omega+Pb*h+Vpp      
      write(*,*) 
      Ppp = eps11*rrT*2.d0*pi*(redrhow/sigma11)**2*
     *(2.d0*(sigma11/(h+2.d0*hwdist))**9/45.d0-
     *(sigma11/(h+2.d0*hwdist))**3/3.d0)/sigma11
      write(*,*) 'Ppp = '     
      write(*,'(1e25.14)') Ppp
      write(*,*) 
      write(*,*)'Pnet+Ppp = '
      write(*,'(1e25.14)')  Pnet+Ppp     
      write(*,*) 
      write(*,*) 'ads = '     
      write(*,'(1e25.14)') ads*dz
      write(*,*) 
      write(*,*) 'ddmax,niter: ',ddmax,niter
      STOP
      END

      subroutine CDMM
      implicit double precision (a-h,o-z)
      include 'dftpol.rdshall.inc'
      fp1S = fdmon(istp1)
      fn1S = fdmon(istp1+2)
      c0Skv = fdmon(istp1+1)
      c1Skv = (fp1S-fn1S)*0.5d0
      c2Skv = (fp1S+fn1S-2.d0*c0Skv)*0.5d0
C      ** EXTRAPOLATION BY USE OF QUADRATIC EXPRESSION **
      fwc = (c0Skv+c1Skv*1.5d0+c2Skv*2.25d0)
      if (fwc.lt.0.d0) fwc = 0.d0
      z = closew-0.5d0*dz
      iii = min(istp1+ism-1,imitt)
      do iz = istp1,iii
      z = z+dz
      zs = closew
      z1 = zs
      z2 = zs+0.5d0*dz
      f1 = fwc
      f2 = fdmon(istp1)
      sancint = f1*rthree*(z1-z)**3
      sanciq = (f1+f2)*(z2-z1)
      sanci4 = 2.d0*(f2-f1)*((z2-z)**4-(z1-z)**4)
      zs = z2-dz
      jjj = min(iz+ism,islut)
      do jz = istp1,jjj-2
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = fdmon(jz+1)
      sanciq = (f1+f2)*(z2-z1)+sanciq
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4
      enddo
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = fdmon(jjj)
      sancint = sancint-f2*rthree*(z2-z)**3+
     *(sanciq+(f1+f2)*(z2-z1))*0.5d0*q2+
     *((f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4)*rdz*rtwelve
      cdmonm(iz) = 0.75d0*sancint
      enddo

      do iz = iii+1,imitt
      z = z+dz
      zs = z-q1
      z1 = zs
      z2 = zs+dz
      f1 = fdmon(iz-ism)
      f2 = fdmon(iz-ism+1)
      sancint = f1*rthree*(z1-z)**3
      sanciq = (f1+f2)*(z2-z1)
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)
      jjj = min(iz+ism,islut)
      do jz = iz-ism+1,jjj-2
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = fdmon(jz+1)
      sanciq = (f1+f2)*(z2-z1)+sanciq
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4
      enddo
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = fdmon(jjj)
      sancint = sancint-f2*rthree*(z2-z)**3+
     *(sanciq+(f1+f2)*(z2-z1))*0.5d0*q2+
     *((f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4)*rdz*rtwelve
      cdmonm(iz) = 0.75d0*sancint
      enddo
      return
      end


      subroutine AVECa1
      implicit double precision (a-h,o-z)
      include 'dftpol.rdshall.inc'
      do iz = istp1,imitt
cc      HS-B2 version:
c      cbdt = cdmonm(iz)
c      convpm(iz) = fdmon(iz)*q3/(1.d0-cbdt)+(tp3-1.d0)*fdmon(iz)*q3
c      ae1(iz) = -dlog(1.d0-cbdt)+(tp3-1.d0)*cbdt*q3
c     Clausius version:
      cbdt = cdmonm(iz)
      convpm(iz) = fdmon(iz)*q3/(1.d0-cbdt)
      ae1(iz) = -dlog(1.d0-cbdt)
cc     C-S version:
c      rxsi = 1.d0/(1.d0-pis*cdmonm(iz))
c      convpm(iz) = fdmon(iz)*rxsi*rxsi*(1.d0+rxsi)*2.d0*pis*q3
c      ae1(iz) = rxsi*(2.d0+rxsi)-3.d0
      enddo
      jz = imitt+1
      do iz = imitt+1,islut
      jz = jz-1
      convpm(iz) = convpm(jz)
      enddo
      return
      end

      subroutine EBLMNEW
      implicit double precision (a-h,o-z)
      include 'dftpol.rdshall.inc'
      fp1S = convpm(istp1)
      c0Skv = convpm(istp1+1)
      fn1S = convpm(istp1+2)
      c1Skv = (fp1S-fn1S)*0.5d0
      c2Skv = (fp1S+fn1S-2.d0*c0Skv)*0.5d0
C      ** EXTRAPOLATION BY USE OF QUADRATIC EXPRESSION **
      fwc = (c0Skv+c1Skv*1.5d0+c2Skv*2.25d0)
      z = closew-0.5d0*dz
      iii = min(istp1+ism-1,imitt)
      do iz = istp1,iii
      z = z+dz
      zs = closew
      z1 = zs
      z2 = zs+0.5d0*dz
      f1 = fwc
      f2 = fp1S
      sancint = f1*rthree*(z1-z)**3
      sanciq = (f1+f2)*(z2-z1)
      sanci4 = 2.d0*(f2-f1)*((z2-z)**4-(z1-z)**4)
      zs = z2-dz
      jjj = min(iz+ism,islut)
      do jz = istp1,jjj-2
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = convpm(jz+1)
      sanciq = (f1+f2)*(z2-z1)+sanciq
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4
      enddo
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = convpm(jjj)
      sancint = sancint-f2*rthree*(z2-z)**3+
     *(sanciq+(f1+f2)*(z2-z1))*0.5d0*q2+
     *((f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4)*rdz*rtwelve
      ttrams = sancint*0.75d0*rq3+ae1(iz)
      umm = 0.d0
      do jz = istp1,islut
      kkk = iabs(jz-iz)
      umm = fdmon(jz)*Phimm(kkk)+umm
      enddo
      ehbclam(iz) = dexp(-ttrams-umm-Vexs(iz)+scalem)
      enddo

      do iz = iii+1,imitt
      z = z+dz
      zs = z-q1
      z1 = zs
      z2 = zs+dz
      f1 = convpm(iz-ism)
      f2 = convpm(iz-ism+1)
      sancint = f1*rthree*(z1-z)**3
      sanciq = (f1+f2)*(z2-z1)
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)
      jjj = min(iz+ism,islut)
      do jz = iz-ism+1,jjj-2
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = convpm(jz+1)
      sanciq = (f1+f2)*(z2-z1)+sanciq
      sanci4 = (f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4
      enddo
      zs = zs+dz
      z1 = zs
      z2 = zs+dz
      f1 = f2
      f2 = convpm(jjj)
      sancint = sancint-f2*rthree*(z2-z)**3+
     *(sanciq+(f1+f2)*(z2-z1))*0.5d0*q2+
     *((f2-f1)*((z2-z)**4-(z1-z)**4)+sanci4)*rdz*rtwelve
      ttrams = sancint*0.75d0*rq3+ae1(iz)
      umm = 0.d0
      do jz = istp1,islut
      kkk = iabs(jz-iz)
      umm = fdmon(jz)*Phimm(kkk)+umm
      enddo
      ehbclam(iz) = dexp(-ttrams-umm-Vexs(iz)+scalem)
      enddo
      return 
      end
