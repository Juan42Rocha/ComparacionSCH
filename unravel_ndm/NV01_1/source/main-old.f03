program main
    ! ======================= 
    ! load modules 
    !
    use my_prec, only: i4b, wp => dp
    use Lib
    use sparseMatrix_Class 
    implicit none
    
    ! ===================================================== 
    ! declare variables 
    ! -----------------------------------------------------
    ! Read form "list_parameters"
    integer( i4b )                :: Nqb             
    integer( i4b )                :: maxRealizations 
    real   ( wp  )                :: num_Of_Projections
    real   ( wp  )                :: convexProb      
    character( len=25 )           :: bnry            
    ! =====================================================
    integer( i4b )                :: dimH            
    integer( i4b )                :: maxTime         
    integer( i4b )                :: nstep              
    ! =====================================================
    real( wp ), allocatable       :: ket_Psi       ( : )
    real( wp ), allocatable       :: vector        ( : )
    ! =====================================================
    integer( i4b ), allocatable   :: domain_Basis  ( : )
    integer( i4b ), allocatable   :: mu_basis      ( : ) 

    !character(len=20)             :: fmtM, fmtV
    ! =====================================================
    type ( sparseMatrix ), allocatable :: Rho      ( : )
    type ( sparseMatrix )              :: tmpRho1, tmpRho2
    type ( sparseMatrix )              :: tmp_Rho
    ! =====================================================
    real( wp ), allocatable       :: coherence     ( : )
    real( wp ), allocatable       :: domains       ( : )
    real( wp ), allocatable       :: magnetization2( : )
    real( wp ), allocatable       :: av_coherence  ( : )
    real( wp ), allocatable       :: av_purity     ( : )
    real( wp ), allocatable       :: trace         ( : )
    integer( i4b ), allocatable   :: equireached   ( : ) 
    real( wp )                    :: cohe
    real( wp )                    :: doma
    real( wp )                    :: mag2
    real( wp )                    :: av_cohe
    real( wp )                    :: av_puri
    ! =====================================================
    real   ( wp  )                :: rndX, rndY, rndZ, rndQ
    real   ( wp  )                :: prb0, prb1, prb2, dom
    real   ( wp  )                :: Prb_GProjection
    real   ( wp  )                :: sumrho                    !TG 
    integer( i4b )                :: i, j, jqb, indx, mm, ERR
    integer( i4b )                :: realization
    integer( i4b )                :: time_step, mc_time_step, equiinc
    character(len=7)              :: char_prb, char_Nqb
    character(len=7)              :: char_maxRealization
    character(len=7)              :: char_Projections
    character( : ), allocatable   :: filename 
    character( : ), allocatable   :: tmp_bnry, tmp_bnry2

    ! ====================================================
    ! load namelist of parameters
    ! ====================================================
    NAMELIST /list_parameters/ Nqb, maxRealizations, &
              num_Of_Projections, convexProb, bnry 
    OPEN ( UNIT=11, FILE='parameters.dat',STATUS='OLD' )
    read ( UNIT=11,  NML=list_parameters               )
    CLOSE( UNIT=11 )

    ! =====================================================
    dimH    = 2 ** Nqb       ! dimension of Hilbert Space
    maxTime = 6  * Nqb      ! maximum time for the evolution
!   maxTime = 10  * Nqb      ! maximum time for the evolution

    ! =====================================================
    ! allocation of variables
    ! =====================================================
    ! variables with dimension of Hilbert space
    allocate ( ket_Psi       ( dimH ),    vector   ( dimH )    ) 
    allocate ( domain_Basis  ( dimH ),    mu_Basis ( dimH )    )
    ! variables with dimension of time evolution
    allocate ( coherence     ( maxTime ), domains  ( maxTime ) )
    allocate ( magnetization2( maxTime )                       )
    allocate ( av_coherence  ( maxTime ), av_purity( maxTime ) )
    allocate ( trace         ( maxTime )                       )
    allocate ( equireached   ( maxTime )                       )
    ! sparse version of density matrix
    allocate (           Rho ( maxTime )                       )

    ! =====================================================
    !              Here start the main program
    ! =====================================================
      call init_random_seed( ) ! initialize seed

!     call random_seed(put= [681655612, -1650387758, -1610344989, &
!             -1320507977,  1355377497,  -916832597,  1586723135, &
!               506551467, -1379293463, -1380096619,  2134632874, &
!             -1887691461])    
!     TG .. to get the same sample of random numbers each time

    ! =====================================================
    ! Print initial data
    ! -----------------------------------------------------
      tmp_bnry = trim( adjustl( bnry ) ) ! neglect empty blanks
      call rnd_perm_of_bnry( tmp_bnry )
      call bin2vec( tmp_bnry, vector )

      if ( MOD(Nqb, 2) /= 0 ) stop ' The number of qubits must be even '

       print '(A)',     '# =========================================== '
       print '(A,I2)',  '# No. of qubits in the chain Nqb = ',Nqb
       print '(A,I6)',  '# No. of realizations            : ',maxRealizations
       print '(A,F4.2)','# convex probability           p = ',convexProb
       print '(A)',     '# Initial configuration          : '//tmp_bnry
       print '(A)',     '# =========================================== '

    ! =====================================================
    ! Load the number of "domains" and "magnetization" for 
    ! each element of the basis
    ! -----------------------------------------------------
    call  getDomainOfBasis( Nqb, domain_Basis ) 
    call  getMagnetizationOfBasis( Nqb, mu_Basis )

    ! =====================================================
    ! Initialize observables
    ! -----------------------------------------------------
       coherence      = 0.0_wp
       domains        = 0.0_wp
       magnetization2 = 0.0_wp
       av_purity      = 0.0_wp
       av_coherence   = 0.0_wp
       trace          = 0.0_wp
       equireached    = 0        !TG number of realizations, which reached 
                                 !   equilibrium
    ! =====================================================   
    ! init to empty sparse version of density matrix
    ! -----------------------------------------------------
      do i = 1, maxTime
         Rho( i ) = sp_Zero( )
      end do

    ! =====================================================
    ! start the evolution
    ! -----------------------------------------------------
      realloop: do realization = 1, maxRealizations   

          !call rnd_perm_of_bnry( tmp_bnry )
          !call bin2vec( tmp_bnry, ket_Psi )

          ket_Psi = vector   ! Initialize |Psi>

          ! === copy Rho(1) to tmoRho1, deallocate Rho(1) in the proccess
          call spCopy_A_To_B( Rho( 1 ), tmpRho1 )    ! deallocate tmpRho1 first
          call vec_To_sparseMatrix ( tmpRho2, ket_Psi ) ! dealloc tmpRho2 first
          Rho( 1 ) = sp_Plus ( tmpRho1, tmpRho2 )

          ! ===============================================
          ! Accumulate Observables
          ! < Observable ( Rho ) >
          ! -----------------------------------------------
          coherence( 1 )      =                                           &
          coherence( 1 )      + l1_norm_of_Psi( ket_Psi )
          domains  ( 1 )      =                                           & 
          domains  ( 1 )      + domains_of_Psi( ket_Psi, domain_Basis )
          magnetization2( 1 ) =                                           & 
          magnetization2( 1 ) + magnetization2_of_Psi( ket_Psi, mu_Basis )

          ! ===============================================
          ! Here start the evolution of the state |Psi>
          ! -----------------------------------------------

          sumrho         = 0.0_wp
          equiinc = 1

          do time_step = 2, maxTime   ! loop for time_step

             ! ============================================
             ! loop to generate one Monte-Carlo time step
             ! --------------------------------------------
             do mc_time_step = 1, Nqb 
                ! =========================================
                ! select a qubit of the chain randomly
                ! -----------------------------------------
                jqb = selectRandomQubit( Nqb )

                ! =========================================
                ! Apply boundary conditions
                ! Shift the chain in case of been necessary   
                ! -----------------------------------------
                if ( jqb == 1 ) then
                   ! ======================================
                   ! Shift:  N --> 1
                   do j = Nqb-1, 1, -1    
                      call applySwap(j, Nqb, ket_Psi)
                   enddo     
                   indx = jqb + 1
                else if ( jqb == Nqb ) then

                   ! ======================================
                   ! Shift:  N <-- 1
                   do j = 1, Nqb-1    
                      call applySwap( j, Nqb, ket_Psi )
                   enddo     
                   indx = jqb - 1
                else
                   indx = jqb     
                endif ! Close block for boundary conditions

                ! =====================================================
                ! Select randomly between clasical or quantum operation
                ! (1-p): Classical,  p: Quantum
                ! -----------------------------------------------------
                call random_number( rndX )
                if ( rndX < ( 1.0 - convexProb ) ) then 
                   ! ============== Intermediated classical-Quantum case     
                   ! ===================================================
                   prb0 = norm2(applyProjector(indx,'P0',Nqb,ket_Psi))**2
                   prb1 = norm2(applyProjector(indx,'P1',Nqb,ket_Psi))**2
                   !prb1 = norm2(ket_Psi2)**2
                   prb2 = 1.0_wp - prb0 - prb1 
                   ! ==================================================
                   ! Select Measurement randomly
                   ! --------------------------------------------------
                   call random_number( rndY )
                   if ( rndY < prb0 ) then
                      call applyMeasurement( indx, 'M0', Nqb, ket_Psi )

                   else if ( ( rndY >= prb0 ).AND.( rndY < (prb0+prb1) ) ) then
                      call applyMeasurement( indx, 'M1', Nqb, ket_Psi )

                   else
                      call random_number( rndZ )
                      if (rndZ < 0.5) then
                         call applyMeasurement( indx, 'M2', Nqb, ket_Psi )

                      else 
                         call applyMeasurement( indx, 'M3', Nqb, ket_Psi )

                      end if
                   end if
                else ! ==================================  Quantum case    
                     ! ==================================================     
                   prb0 = norm2(applyProjector( indx,'P0', Nqb,ket_Psi ) ) ** 2
                   prb1 = 1.0_wp - prb0
                   ! ==================================================
                   ! Select Measurement randomly
                   ! --------------------------------------------------
                   call random_number( rndQ )
                   !write(*,*) rndQ
                   if ( rndQ < prb0 ) then
                      call applyMeasurement( indx, 'M0', Nqb, ket_Psi )
                   else 
                      call applyMeasurement( indx, 'M4', Nqb, ket_Psi )

                   end if
                end if

                ! =============== apply a global projective measurement
                ! =====================================================
                Prb_GProjection = num_Of_Projections / REAL( Nqb, wp )

                call random_number( rndZ )

                if ( rndZ < Prb_GProjection ) &
                   call apply_rnd_projection( ket_Psi )

                   ! =====================================================
                   ! Apply boundary conditions :
                   ! Returns first and last qubit to its initial positions
                   ! -----------------------------------------------------
                if ( jqb == 1 ) then
                   ! ======================================
                   ! Shift:  N <-- 1
                   do j = 1, Nqb-1    
                      call applySwap( j, Nqb, ket_Psi )
                   enddo     
                else if ( jqb == Nqb ) then
                   ! ======================================
                   ! Shift:  N --> 1
                   do j = Nqb-1, 1, -1    
                      call applySwap( j, Nqb, ket_Psi )
                   enddo     
                endif ! Close block for boundary conditions                 
             enddo ! Close loop for MC time step

             ! ============================================
             ! Save sparse Rho for each MC time step
             ! --------------------------------------------
             call spCopy_A_To_B ( Rho( time_step ), tmpRho1 )
             call vec_To_sparseMatrix ( tmpRho2, ket_Psi )
             Rho( time_step ) = sp_Plus ( tmpRho1, tmpRho2 )

             ! ============================================
             ! Accumulate Observables after each MC inter-
             ! mediated step
                  coherence( time_step ) =                                          & 
                  coherence( time_step ) + l1_norm_of_Psi( ket_Psi )
                    domains( time_step ) =                                          &
                    domains( time_step ) + domains_of_Psi( ket_Psi, domain_Basis ) 
             magnetization2( time_step ) =                                          &
             magnetization2( time_step ) + magnetization2_of_Psi( ket_Psi, mu_Basis )
             ! ===
             sumrho = sumrho + sum(Rho( time_step )%row)

!            if (sum(Rho( time_step )%row) < 5) then   ! equilibrium reached
!            if (maxval(abs(ket_Psi)) == 1.0_wp)   then   ! equilibrium reached
             if (sum(abs(ket_Psi(2:dimH-1))) == 0.0_wp) then ! equilibr. reached
               equireached( time_step ) = equireached( time_step ) + equiinc
               equiinc = 0
             endif
!              Rho( time_step+1 : )= Rho (time_step)
!              write(6,'(e16.6)') sumrho
!              call flush(6)
!              cycle realloop
!            endif
          enddo ! Close loop for time_step

          write(6,'(e16.6)') sumrho
          call flush(6)

       ! ===================================================================== 
       !                 save data each 25% of the total of realizations
       ! =====================================================================

          if ( realization == FLOOR( REAL(maxRealizations, 4) * 0.25 ) .OR. &
               realization == FLOOR( REAL(maxRealizations, 4) * 0.50 ) .OR. &
               realization == FLOOR( REAL(maxRealizations, 4) * 0.75 )   ) then

               !         Save data
               ! ======================================================

               !         create the filename for the data file
               ! =====================================================
               write (char_Nqb, '(I2)'  ) Nqb
               write (char_prb, '(F5.3)') convexProb 
               write (char_maxRealization, '(I7)') realization
               write (char_Projections, '(F6.3)') num_Of_Projections
               filename = "../data/rnd_"//tmp_bnry//'_'&
                  //trim(adjustl(char_Nqb))//'_'&
                  //trim(adjustl(char_maxRealization))//'_'//trim(char_prb)&
                  //'_'//trim(adjustl(char_Projections))//".dat"

               !          Open unit to save data
               ! ======================================================
               open(UNIT=11, FILE=filename)
               write( 11, '(A)') '#  time        coherence        domains'//&
                             '        magnetization2         av_coherence'//&
                             '        av_purity        equireached'
               do i = 1, maxTime

                  tmp_Rho = Rho( i )
                  tmp_Rho%sparseVector%values =                             &
                  tmp_Rho%sparseVector%values / realization 

                  av_cohe = getCoherence_spM( tmp_Rho )
                  av_puri = getPurity_spM   ( tmp_Rho )

                  ! Normalize all the observables
                  ! ===================================================
                  cohe = coherence     ( i )  / realization
                  doma = domains       ( i )  / realization
                  mag2 = magnetization2( i )  / realization

                  write( 11, 111) i-1, cohe, doma, mag2, av_cohe, av_puri, &
                    equireached(i)

                  ! Clean temporal variables
                  ! ===================================================

                  tmp_Rho = sp_Zero( )
                  cohe    = 0.0
                  doma    = 0.0
                  mag2    = 0.0
                  av_cohe = 0.0
                  av_puri = 0.0
               end do

               close(unit=11)
          end if
       enddo realloop ! Close loop for realizations


   ! ======================================================
   !                    Save data for total of realizations
   ! ------------------------------------------------------
      do i = 1, maxTime
         Rho( i )%sparseVector%values =                   &
         Rho( i )%sparseVector%values / maxRealizations
         av_coherence( i ) =                              &
         av_coherence( i ) + getCoherence_spM( Rho( i ) )
         av_purity( i )    =                              &
         av_purity( i )    + getPurity_spM   ( Rho( i ) )
         trace( i )        =                              &
         trace( i )        + getTrace_spM    ( Rho( i ) )        
      end do

      ! ===================================================
      ! Normalize all the observables
      ! ---------------------------------------------------
      coherence      = coherence      / maxRealizations
      domains        = domains        / maxRealizations
      magnetization2 = magnetization2 / maxRealizations

      ! ===================================================
      write (char_Nqb, '(I2)'  ) Nqb
      write (char_prb, '(F5.3)') convexProb 
      write (char_maxRealization, '(I7)') maxRealizations
      write (char_Projections, '(F6.3)') num_Of_Projections
      filename = "../data/rnd_"//tmp_bnry//'_'&
          //trim(adjustl(char_Nqb))//'_'&
          //trim(adjustl(char_maxRealization))//'_'//trim(char_prb)&
          //'_'//trim(adjustl(char_Projections))//".dat"

      ! ===================================================
      open(UNIT=11, FILE=filename)
      write( 11, '(A)') '#  time        coherence        domains'//&
                        '        magnetization2         av_coherence'//&
                        '        av_purity'
      write( 11, 111) ( i-1, coherence( i ), domains     ( i ), &
                           magnetization2( i ), av_coherence( i ), &
                                av_purity( i ), equireached(i), i=1,maxTime )
      close(unit=11)

      ! save trace(Rho)
      write(115, '(F16.10)') trace( : )

      !111 FORMAT ( I5,2X,F16.10,2X,F16.10,2X,F16.10 )
      111 FORMAT ( I5,2X,F16.10,2X,F16.10,2X,F16.10,2X,F16.10,2X,F16.10,I12 )

      !print *, FLOOR( REAL(maxRealizations, 4) * 0.25 )
      !print *, FLOOR( REAL(maxRealizations, 4) * 0.50 )
      !print *, FLOOR( REAL(maxRealizations, 4) * 0.75 )      
      
      !                                end of the evolution
      ! ===================================================
      print '(A)',     '# Done.'


 ! ============================================================
 ! Extra functions...
 ! ============================================================

       CONTAINS

          subroutine init_random_seed()
            implicit none
            integer, allocatable :: seed(:)
            integer :: i, n, un, istat, dt(8), pid, t(2), s
            integer(8) :: count, tms
          
            call random_seed(size = n)
            allocate(seed(n))
            ! First try if the OS provides a random number generator
            open(newunit=un, file="/dev/urandom", access="stream", &
                 form="unformatted", action="read", status="old", iostat=istat)
            if (istat == 0) then
               read(un) seed
               close(un)
            else
               ! Fallback to XOR:ing the current time and pid. The PID is
               ! useful in case one launches multiple instances of the same
               ! program in parallel.
               call system_clock(count)
               if (count /= 0) then
                  t = transfer(count, t)
               else
                  call date_and_time(values=dt)
                  tms = (dt(1) - 1970) * 365_8 * 24 * 60 * 60 * 1000 &
                       + dt(2) * 31_8 * 24 * 60 * 60 * 1000 &
                       + dt(3) * 24 * 60 * 60 * 60 * 1000 &
                       + dt(5) * 60 * 60 * 1000 &
                       + dt(6) * 60 * 1000 + dt(7) * 1000 &
                       + dt(8)
                  t = transfer(tms, t)
               end if
               s = ieor(t(1), t(2))
               pid = getpid() + 1099279 ! Add a prime
               s = ieor(s, pid)
               if (n >= 3) then
                  seed(1) = t(1) + 36269
                  seed(2) = t(2) + 72551
                  seed(3) = pid
                  if (n > 3) then
                     seed(4:) = s + 37 * (/ (i, i = 0, n - 4) /)
                  end if
               else
                  seed = s + 37 * (/ (i, i = 0, n - 1 ) /)
               end if
            end if
            call random_seed(put=seed)
          end subroutine init_random_seed 

   

end program
