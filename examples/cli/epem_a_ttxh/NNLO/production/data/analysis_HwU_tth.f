c
c This file contains the default histograms for fixed order runs: it
c only plots the total rate as an example. It can be used as a template
c to make distributions for other observables.
c
c This uses the HwU package and generates histograms in the HwU/GnuPlot
c format. This format is human-readable. After running, the histograms
c can be found in the Events/run_XX/ directory.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine analysis_begin(nwgt,weights_info)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c This subroutine is called once at the start of each run. Here the
c histograms should be declared. 
c
c Declare the histograms using 'HwU_book'.
c     o) The first argument is an integer that labels the histogram. In
c     the analysis_end and analysis_fill subroutines this label is used
c     to keep track of the histogram. The label should be a number
c     starting at 1 and be increased for each plot.
c     o) The second argument is a string that will apear above the
c     histogram. Do not use brackets "(" or ")" inside this string.
c     o) The third, forth and fifth arguments are the number of bis, the
c     lower edge of the first bin and the upper edge of the last
c     bin.
c     o) When including scale and/or PDF uncertainties, declare a
c     histogram for each weight, and compute the uncertainties from the
c     final set of histograms
c
      implicit none
c When including scale and/or PDF uncertainties the total number of
c weights considered is nwgt
      integer nwgt
c In the weights_info, there is an text string that explains what each
c weight will mean. The size of this array of strings is equal to nwgt.
      character*(*) weights_info(*)
c Initialize the histogramming package (HwU). Pass the number of
c weights and the information on the weights:
      call HwU_inithist(nwgt,weights_info)
c declare (i.e. book) the histograms
      call HwU_book(1,'total rate      ', 5,0.5d0,5.5d0)
      call HwU_book(2,'total rate Born ', 5,0.5d0,5.5d0)
c momentum of the Higgs in the frame of the collision: size, transverse
c part, size with the weight P2 of cos theta, and cos theta
      call HwU_book(3,'H p             ',72,0d0,180d0)
      call HwU_book(4,'H p Born        ',72,0d0,180d0)
      call HwU_book(5,'H pt            ',72,0d0,180d0)
      call HwU_book(6,'H pt Born       ',72,0d0,180d0)
      call HwU_book(7,'H p P2          ',72,0d0,180d0)
      call HwU_book(8,'H p P2 Born     ',72,0d0,180d0)
      call HwU_book(9,'H cos           ',40,-1d0,1d0)
      call HwU_book(10,'H cos Born      ',40,-1d0,1d0)
c the same for the top, and the masses of the pairs t tbar and t H
      call HwU_book(11,'t p             ',76,0d0,190d0)
      call HwU_book(12,'t p Born        ',76,0d0,190d0)
      call HwU_book(13,'t pt            ',76,0d0,190d0)
      call HwU_book(14,'t pt Born       ',76,0d0,190d0)
      call HwU_book(15,'t cos           ',40,-1d0,1d0)
      call HwU_book(16,'t cos Born      ',40,-1d0,1d0)
      call HwU_book(17,'m ttx           ',52,345d0,475d0)
      call HwU_book(18,'m ttx Born      ',52,345d0,475d0)
      call HwU_book(19,'m tH            ',54,295d0,430d0)
      call HwU_book(20,'m tH Born       ',54,295d0,430d0)
      return
      end


cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine analysis_end(dummy)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c This subroutine is called once at the end of the run. Here the
c histograms are written to disk. Note that this is done for each
c integration channel separately. There is an external script that will
c read the HwU data files in each of the integration channels and
c combines them by summing all the bins in a final single HwU data file
c to be put in the Events/run_XX directory, together with a gnuplot
c file to convert them to a postscript histogram file.
      implicit none
      double precision dummy
      call HwU_write_file
      return                
      end


cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine analysis_fill(p,istatus,ipdg,wgts,ibody)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c This subroutine is called for each n-body and (n+1)-body configuration
c that passes the generation cuts. Here the histrograms are filled.
      implicit none
c This includes the 'nexternal' parameter that labels the number of
c particles in the (n+1)-body process
      include 'nexternal.inc'
c This is an array which is '-1' for initial state and '1' for final
c state particles
      integer istatus(nexternal)
c This is an array with (simplified) PDG codes for the particles. Note
c that channels that are combined (i.e. they have the same matrix
c elements) are given only 1 set of PDG codes. This means, e.g., that
c when using a 5-flavour scheme calculation (massless b quark), no
c b-tagging can be applied.
      integer iPDG(nexternal)
c The array of the momenta and masses of the initial and final state
c particles in the lab frame. The format is "E, px, py, pz, mass", while
c the second dimension loops over the particles in the process. Note
c that these are the (n+1)-body particles; for the n-body there is one
c momenta equal to all zero's (this is not necessarily the last particle
c in the list). If one uses IR-safe obserables only, there should be no
c difficulty in using this.
      double precision p(0:4,nexternal)
c The weight of the current phase-space point is wgts(1). If scale
c and/or PDF uncertainties are included through reweighting, the rest of
c the array contains the list of weights in the same order as described
c by the weigths_info strings in analysis_begin
      double precision wgts(*)
c The ibody variable is:
c     ibody=1 : (n+1)-body contribution
c     ibody=2 : n-body contribution (excluding the Born)
c     ibody=3 : Born contribution
c The histograms need to be filled for all these contribution to get the
c physics NLO results. (Note that the adaptive phase-space integration
c is optimized using the sum of the contributions, therefore plotting
c them separately might lead to larger than expected statistical
c fluctuations).
      integer ibody
c local variable
      double precision var,ph,pt,co,wp(1000),pair(0:3,2),v(5)
      integer i,j,k
c
c Fill the histograms here using a call to the HwU_fill()
c subroutine. The first argument is the histogram label, the second is
c the numerical value of the variable to plot for the current
c phase-space point and the final argument is the weight of the current
c phase-space point.
      var=1d0
c always fill the total rate
      call HwU_fill(1,var,wgts)
c only fill the total rate for the Born when ibody=3
      if (ibody.eq.3) call HwU_fill(2,var,wgts)
      do i=1,nexternal
        if (istatus(i).eq.1.and.ipdg(i).eq.25) then
          pt=dsqrt(p(1,i)**2+p(2,i)**2)
          ph=dsqrt(pt**2+p(3,i)**2)
          co=p(3,i)/ph
          do j=1,1000
            wp(j)=0d0
          enddo
          wp(1)=wgts(1)*(1.5d0*co**2-0.5d0)
          call HwU_fill(3,ph,wgts)
          call HwU_fill(5,pt,wgts)
          call HwU_fill(7,ph,wp)
          call HwU_fill(9,co,wgts)
          if (ibody.eq.3) then
            call HwU_fill(4,ph,wgts)
            call HwU_fill(6,pt,wgts)
            call HwU_fill(8,ph,wp)
            call HwU_fill(10,co,wgts)
          endif
        endif
      enddo
c top, t tbar and t H
      do k=1,2
        do j=0,3
          pair(j,k)=0d0
        enddo
      enddo
      do i=1,nexternal
        if (istatus(i).eq.1) then
          do j=0,3
            if (iabs(ipdg(i)).eq.6) pair(j,1)=pair(j,1)+p(j,i)
            if (ipdg(i).eq.6.or.ipdg(i).eq.25) pair(j,2)=pair(j,2)+p(j,i)
          enddo
          if (ipdg(i).eq.6) then
            v(2)=dsqrt(p(1,i)**2+p(2,i)**2)
            v(1)=dsqrt(v(2)**2+p(3,i)**2)
            v(3)=p(3,i)/v(1)
          endif
        endif
      enddo
      do k=1,2
        v(3+k)=dsqrt(max(0d0,pair(0,k)**2-pair(1,k)**2-pair(2,k)**2
     &        -pair(3,k)**2))
      enddo
      do k=1,5
        call HwU_fill(9+2*k,v(k),wgts)
        if (ibody.eq.3) call HwU_fill(10+2*k,v(k),wgts)
      enddo
      return
      end
