*CMZ :          16/12/2025  16.12.27  by  Michael Scheer
*-- Author :    Michael Scheer   16/12/2025
      program urad_read_wigner_main

      use omp_lib
      use uradphasemod
      use wignermod

      call util_read_wigner("urad_phase.wig")

      end

      include '/home/scheer/urp/for/util_read_wigner.f'
