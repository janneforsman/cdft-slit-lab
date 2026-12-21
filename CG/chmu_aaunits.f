      program platem
      implicit double precision (a-h,o-z)
      pi = acos(-1.d0)
      bdm = 0.035/3.405**3
      bdt = 0.035
c      kT = 1.2*119.76
      es22mm = -32.d0*pi*119.76/9.d0
      aex1 = -dlog(1.d0-bdt)
      exchempp = aex1+bdt/(1.d0-bdt)
      chempp = 1.2*119.76*dlog(bdm)+exchempp+bdt*es22mm
      write(*,*) 'chempp = ',chempp
      write(*,*) 1.2*119.76*dlog(bdm),exchempp,bdt*es22mm
      stop
      end
