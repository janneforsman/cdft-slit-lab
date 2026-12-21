       program calculateptvir
       implicit double precision (a-h,o-z)
       dimension h(100),Fnet(100),Pnet(100)
       character string*80 
       iFc = 11
       open (iFc,file='Fh',form='formatted')
       rewind iFc
       idPc = 12
       open (idPc,file='dFh',form='formatted')
       rewind idPc
       iPc = 13
       open (iPc,file='Ph',form='formatted')
       rewind iPc
       ig = 16
       minig = ig
       open (ig,file='h4',form='formatted')
       ig = ig+1
       open (ig,file='h4.2',form='formatted')
       ig = ig+1
       open (ig,file='h4.4',form='formatted')
       ig = ig+1
       open (ig,file='h4.6',form='formatted')
       ig = ig+1
       open (ig,file='h4.8',form='formatted')
       ig = ig+1
       open (ig,file='h5',form='formatted')
       ig = ig+1
       open (ig,file='h5.2',form='formatted')
       ig = ig+1
       open (ig,file='h5.4',form='formatted')
       ig = ig+1
       open (ig,file='h5.6',form='formatted')
       ig = ig+1
       open (ig,file='h5.8',form='formatted')
       ig = ig+1
       open (ig,file='h6',form='formatted')
       ig = ig+1
       open (ig,file='h6.2',form='formatted')
       ig = ig+1
       open (ig,file='h6.4',form='formatted')
       ig = ig+1
       open (ig,file='h6.6',form='formatted')
       ig = ig+1
       open (ig,file='h6.8',form='formatted')
       ig = ig+1
       open (ig,file='h7',form='formatted')
       ig = ig+1
       open (ig,file='h7.2',form='formatted')
       ig = ig+1
       open (ig,file='h7.4',form='formatted')
       ig = ig+1
       open (ig,file='h7.6',form='formatted')
       ig = ig+1
       open (ig,file='h7.8',form='formatted')
       ig = ig+1
       open (ig,file='h8',form='formatted')
       ig = ig+1
       open (ig,file='h8.2',form='formatted')
       ig = ig+1
       open (ig,file='h8.4',form='formatted')
       ig = ig+1
       open (ig,file='h8.6',form='formatted')
       ig = ig+1
       open (ig,file='h8.8',form='formatted')
       ig = ig+1
       open (ig,file='h9',form='formatted')
       ig = ig+1
       open (ig,file='h9.2',form='formatted')
       ig = ig+1
       open (ig,file='h9.4',form='formatted')
       ig = ig+1
       open (ig,file='h9.6',form='formatted')
       ig = ig+1
       open (ig,file='h9.8',form='formatted')
       ig = ig+1       
       open (ig,file='h10',form='formatted')       
       maxig = ig
       do ig = minig,maxig
       rewind ig
       do i = 1,9      
       read(ig,'(a)') string
       enddo
       read(string(9:23),*) h(ig)
       write(*,*) 'h(ig) = ',h(ig)
 52    read(ig,'(a)') string
c       write(*,*) string(1:11)
       if (string(1:11).eq.' grand pot.') then
       read(ig,'(a)') string
       read(ig,'(a)') string          
       read(string(1:80),*) Fnet(ig)
       write(*,*) Fnet(ig)
       do i = 1,5
       read(ig,'(a)') string
       enddo
       read(string(1:80),*) Pnet(ig)       
       else
       goto 52
       endif
       enddo
       do ig = minig,maxig
       write(iPc,*) h(ig),Pnet(ig),Pnet(ig)-Pnet(maxig)
       write(iFc,*)h(ig),Fnet(ig)-Fnet(maxig),Fnet(ig)
       enddo
       ig = maxig-1
       Pdnm = -(Fnet(ig+1)-Fnet(ig))/(h(ig+1)-h(ig))
       do ig = minig,maxig-1
       Pdnet = -(Fnet(ig+1)-Fnet(ig))/(h(ig+1)-h(ig))
       s = h(ig)+0.5d0*(h(ig+1)-h(ig))
       write(idPc,*) s,Pdnet,Pdnet-Pdnm
       enddo
       STOP
       END




