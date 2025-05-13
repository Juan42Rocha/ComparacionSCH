!
! Program description
!
!
! Input parameters
!
!               Nqb : number of qubits
!           maxTime : number of Monte-Carlo time steps (MCTS) to be executed
!   maxRealizations : number of realizations (sample size)
!    numProjections : number of measurements per MCTS (measurement rate <= Nqb)

!  modeInitialState : 0  random initial state
!                     1  random initial state kept fixed
!                     2  fixed initial state (bnry)
!
!     modeSelection : 0  random selection
!                     1  sequential step-1
!                     2  sequential step-2 (n/2-1, 1 1-step, n/2-1)
!                     3  sequential step-3
!                     4  random selection kept fixed
!
! Program 

 program main
 use my_prec, only: i4b, wp => dp
 use Lib
 use sparseMatrix_Class
 use omp_lib
 implicit none
!                                                                    Parameters 
! -----------------------------------------------------------------------------
 integer( i4b )      :: Nqb              ! number of qubits
 integer( i4b )      :: maxTime          ! number of MCTS to be executed
 integer( i4b )      :: maxRealizations  ! sample size
 real   ( wp  )      :: numProjections   ! Measurement rate
 integer( i4b )      :: modeInitstate    ! (0-2)
 integer( i4b )      :: modeSelection    ! (0-4)
 character( len=25 ) :: char_bnry_in     ! Init state 
 character( len=1 )  :: Ncase            ! Case of simulation 

 character(:), allocatable :: char_bnry  ! Actual init state for each realiz.
 integer( i4b )      :: outSamSize(4)    ! Sample sizes for output

!                                                   Variables initialized once
! -----------------------------------------------------------------------------
 integer( i4b ),     allocatable :: domain_Basis  ( : )
 integer( i4b ),     allocatable :: mu_Basis      ( : )
 integer( i4b ),     allocatable :: rndUKF        ( : )
 integer( i4b )                  :: dimH, npart
 real( wp )                      :: rateProj         ! numProjections/Nqb

!                                                   Variables for the dynamics 
! -----------------------------------------------------------------------------
  real( wp ),        allocatable :: ket_Psi ( : ), ket_Psi1( : )
  real( wp ),        allocatable :: ket_Psi2( : ), ket_Psi3( : )

!type(sparseMatrix), allocatable :: Rho( : ), Rho1( : ), Rho2( : ), Rho3( : )
!type(sparseMatrix)              :: tmpRho, tmpRho2

!                                                           Output observables
! -----------------------------------------------------------------------------
 real( wp ),         allocatable :: domains(:)  , magnetization2(:),           &
                                    coherence(:), av_coherence(:)  ,           &
                                    av_purity(:), trace(:),                    &
                                    ProbabilityDistribution(:,:), ProbEq(:)
 integer( i4b ),     allocatable :: equireached(:)
 real( wp )                      :: doma, mag2, cohe, av_cohe, av_puri, sumrho,&
                                    av_ProbEq

!                                                          Auxiliary variables
! -----------------------------------------------------------------------------
 integer( i4b )    :: equiinc, iqb, jqb, kqb, lqb, indx, jndx, kndx, lndx
 integer( i4b )    :: i,j, realization, time_step, mc_time_step
 real( wp )        :: prb, rnd

 character(len=9)  :: char_mode
 character(len=6)  :: char_numP
 character(len=14) :: char_maxR
 character( : ), allocatable :: filename, filename2, prename


!                                     Load parameters from file "parameters.dat"
! -----------------------------------------------------------------------------
 NAMELIST /list_of_pars/ Nqb, maxTime, maxRealizations, Ncase, numProjections,&
                         modeInitstate, modeSelection,   char_bnry_in
 open(  11, file='parameters.dat', status='old' )
 read(  11, NML= list_of_pars )
 close( 11 )
  
!                                                check Ncase and numProjections
! -----------------------------------------------------------------------------
 if( (Ncase .EQ. "H") .OR. (Ncase .EQ. "S") ) then
    numProjections = 0
 else if ( Ncase .EQ. "C" ) then
    numProjections = Nqb
 end if


!                              select random initial state (not fixed or fixed)
! -----------------------------------------------------------------------------
 char_bnry = trim( adjustl( char_bnry_in ) )
 if ( modeInitstate < 2 ) then      ! random initial state (not fixed or fixed)
   call rnd_perm_of_bnry( char_bnry ) 
 end if

!                                                       Sample sizes for output
! -----------------------------------------------------------------------------
 do i = 1, 4                           
 outSamSize( i ) = ( maxRealizations * i ) / 4
 enddo

!                                                            print initial data
! -----------------------------------------------------------------------------
 call print_info()

!                               get info of the modeInitstate and modeSelection
! -----------------------------------------------------------------------------
 prename  = give_ModeEvolutionInfo()

!                            be sure every parameter has been setting correctly
! -----------------------------------------------------------------------------
 call checkParameter_be_Corect() 
 print *, 'rateProj = ', rateProj

!                                      Initialize random number generator (RNG)
! -----------------------------------------------------------------------------
 call init_random_seed( ) ! initialize seed

!     call random_seed(put= [681655612, -1650387758, -1610344989, &
!             -1320507977,  1355377497,  -916832597,  1586723135, &
!               506551467, -1379293463, -1380096619,  2134632874, &
!             -1887691461])    
!     TG .. to get the same sample of random numbers each time


!       Allocation of variables: Observables calculated on the run from ket_Psi
! -----------------------------------------------------------------------------
 allocate( domains(maxTime), magnetization2(maxTime), coherence(maxTime) ,    &
         ProbEq(maxTime))

!                        Observables calculated from the average density matrix
! -----------------------------------------------------------------------------
 allocate ( av_coherence(maxTime),                                            &
            av_purity(maxTime ),   equireached(maxTime), trace(maxTime) )
  
 domains        = 0.0_wp
 magnetization2 = 0.0_wp
 coherence      = 0.0_wp
 av_coherence   = 0.0_wp
 av_purity      = 0.0_wp
 equireached    = 0              ! number of realizations, reached equilibrium
 trace          = 0.0_wp
 ProbEq         = 0.0_wp 
 

!                                                   Variables for the dynamics
! -----------------------------------------------------------------------------
 dimH= 2**Nqb
 
 allocate( domain_Basis( dimH ), mu_Basis( dimH ),                           &
           ProbabilityDistribution( Nqb**2-Nqb+2, maxTime ) )
 allocate( ket_Psi( dimH ), ket_Psi1( dimH ), ket_Psi2( dimH ), ket_Psi3( dimH ) )
!allocate( Rho( maxTime  ), Rho1( maxTime  ), Rho2( maxTime  ), Rho3( maxTime  ) )

!do i = 1, maxTime
!  Rho ( i ) = sp_Zero( )
!  Rho1( i ) = sp_Zero( )
!  Rho2( i ) = sp_Zero( )
!  Rho3( i ) = sp_Zero( )
!end do

 call getDomainOfBasis( Nqb, domain_Basis )
 call getMagnetizationOfBasis( Nqb, mu_Basis )

 ProbabilityDistribution = 0.0_wp


!                                                   start samples and evolution
! -----------------------------------------------------------------------------
 allocate( rndUKF( Nqb ) ) ! random sequence for basic operations but kept the
 call rperm( Nqb, rndUKF ) ! same sequence for all realizations
 
!do i = 1, maxTime
!  Rho ( i ) = sp_Zero( )
!end do

 npart= 1
 !$omp parallel do private(realization,ket_Psi,char_bnry)
 !reduction(+:domains,magnetization2,ProbEq,ProbabilityDistribution,coherence,equireached)
 do realization= 1, maxRealizations

   char_bnry = trim( adjustl( char_bnry_in ) )
  
   if (modeInitstate == 0) call rnd_perm_of_bnry(char_bnry)
   call bin2vec(char_bnry, ket_Psi)

!  sumrho  = 0.0_wp       ! to compute total number of elements of Rho(:) 
   equiinc = 1            ! equilibrium not reached yet, when reached
                          ! equireached is incremented and equiinc set to zero

   !                                                         get time evolution
   ! --------------------------------------------------------------------------


!  call timeEvolution_of_Psi( Nqb     , equireached, modeSelection , sumrho   ,&
!                             maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
!                             ket_Psi , domains    , magnetization2, coherence,&
!                             rndUKF  , Rho )

   call timeEvolution_of_Psi( Nqb     , equireached, modeSelection ,           &
                              maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
                              ket_Psi , domains    , magnetization2, coherence,&
                              ProbEq  , &
                              rndUKF  , ProbabilityDistribution , Ncase  )

 end do 
 !$omp end parallel do

 call save_Data()

!do i = 1, maxTime
!  Rho1( i ) = sp_Zero( )
!end do

 npart= 2
 !$omp parallel do private(realization,ket_Psi,char_bnry)
 !reduction(+:domains,magnetization2,ProbEq,ProbabilityDistribution,coherence,equireached)
 do realization= 1, maxRealizations

   char_bnry = trim( adjustl( char_bnry_in ) )

   if (modeInitstate == 0) call rnd_perm_of_bnry(char_bnry)
   call bin2vec(char_bnry, ket_Psi)

   sumrho= 0.0_wp         ! to compute total number of elements of Rho(:) 
   equiinc = 1            ! equilibrium not reached yet, when reached
                          ! equireached is incremented and equiinc set to zero    2nd partition
  
!  call timeEvolution_of_Psi( Nqb     , equireached, modeSelection , sumrho   ,&
!                             maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
!                             ket_Psi , domains    , magnetization2, coherence,&
!                             rndUKF  ,  Rho1)

   call timeEvolution_of_Psi( Nqb     , equireached, modeSelection ,           &
                              maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
                              ket_Psi , domains    , magnetization2, coherence,&
                              ProbEq  , &
                              rndUKF  , ProbabilityDistribution, Ncase    )

 end do
 !$omp end parallel do
!do i = 1, maxTime
!  Rho ( i ) = sp_plus( Rho(i) , Rho1(i) )
!  Rho1( i ) = sp_Zero( )
!end do

 call save_Data()

 npart= 3
 !$omp parallel do private(realization,ket_Psi,char_bnry)
 !reduction(+:domains,magnetization2,ProbEq,ProbabilityDistribution,coherence,equireached)
 do realization= 1, maxRealizations

   char_bnry = trim( adjustl( char_bnry_in ) )

   if (modeInitstate == 0) call rnd_perm_of_bnry(char_bnry)
   call bin2vec(char_bnry, ket_Psi)

   sumrho= 0.0_wp         ! to compute total number of elements of Rho(:) 
   equiinc = 1            ! equilibrium not reached yet, when reached
                          ! equireached is incremented and equiinc set to zero     3rd partition
  
!  call timeEvolution_of_Psi( Nqb     , equireached, modeSelection , sumrho   ,&
!                             maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
!                             ket_Psi , domains    , magnetization2, coherence,&
!                             rndUKF  ,  Rho1 )

   call timeEvolution_of_Psi( Nqb     , equireached, modeSelection ,           &
                              maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
                              ket_Psi , domains    , magnetization2, coherence,&
                              ProbEq  , &
                              rndUKF  , ProbabilityDistribution, Ncase    )

 end do
 !$omp end parallel do
!do i = 1, maxTime
!  Rho ( i ) = sp_plus( Rho(i) , Rho1(i) )
!  Rho1( i ) = sp_Zero( )
!end do

 call save_Data()

 npart= 4
 !$omp parallel do private(realization,ket_Psi,char_bnry)
 !reduction(+:domains,magnetization2,ProbEq,ProbabilityDistribution,coherence,equireached)
 do realization= 1, maxRealizations

   char_bnry = trim( adjustl( char_bnry_in ) )

   if (modeInitstate == 0) call rnd_perm_of_bnry(char_bnry)
   call bin2vec(char_bnry, ket_Psi)

   sumrho= 0.0_wp         ! to compute total number of elements of Rho(:) 
   equiinc = 1            ! equilibrium not reached yet, when reached
                          ! equireached is incremented and equiinc set to zero    4th partition
  
!  call timeEvolution_of_Psi( Nqb     , equireached, modeSelection , sumrho   ,&
!                             maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
!                             ket_Psi , domains    , magnetization2, coherence,&
!                             rndUKF  ,  Rho1 )

   call timeEvolution_of_Psi( Nqb     , equireached, modeSelection ,           &
                              maxTime , rateProj   , domain_Basis  , mu_Basis ,& 
                              ket_Psi , domains    , magnetization2, coherence,&
                              ProbEq  , &
                              rndUKF  , ProbabilityDistribution, Ncase    )

 end do
 !$omp end parallel do
!do i = 1, maxTime
!  Rho( i ) = sp_plus( Rho(i) , Rho1(i) )
!end do

 call save_Data()

 print '(A)', '# Done.'

!                                                              End main program 
!==============================================================================
CONTAINS

 subroutine funtest()
   implicit none

   kqb = kqb +1
 end subroutine

 subroutine print_Info()
   implicit none

    print '(A)',     ''
    print '(A,I2)',  '# No. of qubits in the chain Nqb = ',Nqb
    print '(A,I3)',  '# No. of MC time steps: maxTime  = ',maxTime
    print '(A,I8)',  '# No. of realizations            = ',maxRealizations
    print '(A)'   ,  '# Ncase of simulation            = '//Ncase
    print '(A,F6.3)','# Rate of global Projections     = ',numProjections
    print '(A,I2)',  '# mode Init. state               = ',modeInitstate
    print '(A,I2)',  '# Selection mode                 = ',modeSelection
    print '(A)',     '# Initial configuration          : '//char_bnry
    print '(A)',     '#'
 end subroutine

 function give_ModeEvolutionInfo () result ( charInfo )
    implicit none
    character(:), allocatable :: charInfo

    write( char_mode, '(A,A,I1,I1,A,I2,A)') 'MI', Ncase, modeInitstate, modeSelection,   &
                      '_', Nqb, '_'
    
    write( char_numP, '(F6.3)') numProjections
    if (modeInitstate == 0) then
      charInfo = char_mode//trim(adjustl(char_numP))
    else
      charInfo = char_mode//char_bnry//"_"//trim(adjustl(char_numP))
    end if
 end function
 
 subroutine checkParameter_be_Corect()
    implicit none

    if (Nqb /= len(char_bnry)) then
      print '(A)',                                                               &
      'ERROR : number of qubits does /= length of initial configuration'
      stop
    end if
    if (mod(Nqb, 2) /= 0) then
      print '(A)', 'ERROR : The number of qubits must be even'
      stop
    end if

    rateProj= numProjections/real(Nqb,wp)
    if (rateProj > 1.0_wp) then
      print '(A)',                                                               &
      'ERROR : number of global measurements per elementary time step > 1'
      stop
    end if
 end subroutine





 ! ===========================================================================
 !
 !
 subroutine save_Data()
   implicit none
    
     if (1000*(maxRealizations/1000) == maxRealizations) then
       write( char_maxR, '(I8,A)') npart*maxRealizations/1000,'k'
     else
       write( char_maxR, '(I8)')   npart*maxRealizations
     end if
     filename  = '../data/'//prename//'_'//trim( adjustl(char_maxR))//'.dat'
     filename2 = '../data/PD/'//prename//'_'//trim( adjustl(char_maxR))//'_PD.dat'
     write(6,'(3A)') '#',filename,'#'
     write(6,'(3A)') '#'
     write(6,'(3A)') '#',filename2,'#'


     open(11, FILE=filename)
    !write(11, '(A)') '# time     coherence       domains        magnetization2   '//    &
    !                 'av_coherence   av_purity   equireached'

     write(11, '(A)') '# time     coherence           domains         ProbEq        magnetization2   equireached'

    !tmpRho = sp_Zero()         
     do i= 1,maxTime

      !tmpRho  = Rho( i )
      !tmpRho%sparseVector%values = tmpRho%sparseVector%values / (npart*realization)
      !av_cohe = getCoherence_spM( tmpRho )
      !av_puri = getPurity_spM( tmpRho )

       doma = domains       ( i ) / ( npart*maxRealizations ) 
       mag2 = magnetization2( i ) / ( npart*maxRealizations )
       cohe = coherence     ( i ) / ( npart*maxRealizations )
       av_ProbEq = ProbEq   ( i ) / ( npart*maxRealizations )
      !write(11, 111) i, cohe, doma, mag2, av_cohe, av_puri, equireached(i)
       write(11, 111) i, cohe, doma, av_ProbEq, mag2, equireached(i)
     end do
     print*, "Prob. Eq. Final = ", av_ProbEq , " con  " , maxTime ,"  Pasos de montecarlo"
     close(11) 

     open(12, FILE=filename2)
     ! ProbabilityDistribution =  ProbabilityDistribution / ( realization )
     do i = 1, Nqb**2-Nqb+2
        write(12, *) ProbabilityDistribution(i,:)/ ( npart*maxRealizations )
     end do
     close(12) 

  !111 format( I5,2X,F16.10,2X,F16.10,2X,F16.10,2X,F16.10,2X,F16.10,I12 )
   111 format( I5,2X,F16.10,2X,F16.10,2X,F16.10,2X,F16.10,2X,I12 )
 end subroutine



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
