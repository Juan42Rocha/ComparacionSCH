
! Input parameters
!
!               Nqb : number of qubits
!           maxTime : number of Monte-Carlo time steps (MCTS) to be executed
!   maxRealizations : number of realizations (sample size)
!    numProjections : number of measurements per MCTS (measurement rate <= Nqb)

!  modeInitialState : 0  random initial state
!                     1  random initial state kept fixed
!                     1  fixed initial state (bnry)
!
!     modeSelection : 0  random selection
!                     1  sequential step-1
!                     2  sequential step-2 (n/2-1, 1 1-step, n/2-1)
!                     3  sequential step-3
!
! Program structure

 realloop: do realization= 1, maxRealizations

   equiinc = 1                   ! equilibrium not reached yet

   do time_step= 1, maxTime
     if (equiinc == 1) then      ! otherwise no further evolution
       do mc_time_step= 1, Nqb

         jqb= selectQubit(modeSelection)  ! qubit to apply elem. operation
 
                                        ! apply swaps of jqb points at boundary

                                        ! apply elementary operation

                                        ! undo swaps if necessary

                                        ! eventually apply basis-measurement
       enddo   ! MCTS completed
     endif

     Rho(time_step) = Rho(time_step) + vec-to-rho(ketPsi)

         coherence(time_step) = ...
            domains(time_step)= ...
     magnetization2(time_step)= ...
    
     if ("equilibrium reached") then
       equireached(time_step)= ...
       equiinc = 0
     end if

   enddo   ! time evolution ended

   if (realization == samsize1) .or. (realization == samsize1) .or.           &
      (realization == samsize1) .or. (realization == maxRealizations) then

   endif 
 enddo realloop

