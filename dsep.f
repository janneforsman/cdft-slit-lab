      program platem
      implicit double precision (a-h,o-z)
      isep = 49
      idsep = 54
      open (isep,file='separation',form='formatted')
      open (idsep,file='dsep',form='formatted')
      rewind isep
      rewind idsep
      read(idsep,*) dsep
      read(isep,*) sep
      rewind isep
      write(isep,*) sep+dsep
      stop
      end
