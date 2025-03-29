module Lib
   use my_prec, only: i4b, wp =>dp
   use sparseMatrix_Class 
   implicit none
   
   contains
   
    ! =================================
    ! dec2bin:
    !----------------------------------
    ! Returns a binary representation of d as a string with
    ! at least n bits.   abs(d) < 2^52
    !
    function dec2bin(d, n)
       use my_prec, only: i4b
       implicit none
       ! ==================== 
       ! INPUT  data:
       integer(i4b), intent(in)          :: d
       integer(i4b), intent(in),optional :: n
       ! ====================
       ! Local variables
       character(len=53) :: tmp
       integer(i4b)      :: n_
       character(len=8)  :: f
       !=====================
       ! OUTPUT data:
       character(len=:),allocatable :: dec2bin
          if (present(n)) then
             n_ = min(n, 53)
             write(f,'(i2)') n_
             f = '(B' // trim(adjustl(f)) // '.' // trim(adjustl(f)) // ')'
          else
             f = '(B53)'
          endif

          write(tmp,f) d
          dec2bin = trim(adjustl(tmp))
    end function
    
    !==================================
    ! bin2dec:
    !----------------------------------
    ! Returns the decimal representation of a binary integer
    ! bnry    : Integer number in binary representation
    ! bin2dec : integer number in decimal notation
    !
    function bin2dec(bnry) result(dcml)
       use my_prec, only: i4b      
       implicit none
       ! ==================== 
       ! INPUT  data:  
       character(len=*), intent(in) :: bnry
       ! ====================
       ! OUTPUT data: 
       integer(i4b) :: dcml
          read(bnry, '(B64)') dcml
    end function
    
    
    !=======================================
    ! bin2vec:
    !---------------------------------------
    ! Returns the vector representation of a binary configuration  
    !  Given a bases for N qubits {|00...0>, |0...01>, ... , |11...1>}
    !  with the following vectorial representation
    ! !00...0> => (1 0 ... 0)^T ; 
    ! |0...01> => (0 1 0 ... 0)^T; 
    ! ...
    ! |11...1> => (0 ... 0 1)^T.
    ! vec(j) = (0 0 ... 0 1 0 ... 0)^T:  is a column vector with one 
    ! element equal to 1 at position 'j' and the remaining elements 
    ! equal to 0.
    !
    subroutine bin2vec(bnry, vec)
        use my_prec, only: i4b, wp => dp
        implicit none
        ! ==================== 
        ! INPUT  data: 
        character(len=*), intent(in)    :: bnry
        real(wp),         intent(inout) :: vec(:)
        !====================
        ! Local variables
        integer(i4b) :: dcml
           dcml = bin2dec(bnry)
           vec  = 0.0_wp
           vec(dcml+1) = 1.0_wp
    end subroutine 
    
    
    !==================================
    ! vec2bin:
    !----------------------------------
    !
    subroutine vec2bin(vec, bnry)
        use my_prec, only: i4b
        implicit none
        ! ==================== 
        ! INPUT  data:    
        real(wp),         intent(in)    :: vec(:)
        character(len=*), intent(inout) :: bnry
        !====================
        ! Local variables
        integer(i4b) :: indx, nb
           nb   = len(bnry, i4b)        
           indx = MAXLOC(vec,1)
           
           bnry = ''
           
           bnry = dec2bin(indx-1, nb)
    end subroutine


    !==================================
    ! getDomainNumber :
    !----------------------------------
    !
    function getDomainNumber(bnr)
       use my_prec, only: i4b
       implicit none
       ! ==================== 
       ! INPUT  data: 
       character(len=*), intent(in) :: bnr
       ! ====================
       ! OUTPUT data:         
       integer(i4b)  :: getDomainNumber
       !====================
       ! Local variables
       integer(i4b) :: indx, dm, dnum
          dnum = 0
          dm   = len(bnr, i4b) 
          
          do indx=1, dm-1
              if(bnr(indx:indx) /= bnr(indx+1:indx+1)) then
                  dnum = dnum + 1
              end if
          end do
          if(bnr(dm:dm) /= bnr(1:1)) then
              dnum = dnum + 1
          end if
          getDomainNumber = dnum
    end function

    !=============================================
    ! getMagnetization
    !
    function getMagnetization ( bnr) result ( mu )
       implicit none 
       character( len=* ), intent( in ) :: bnr
       integer( i4b )                   :: mu
       ! === local variables
       integer( i4b ) :: indx, len_bnr, npos, nneg
       ! ===
       mu      = 0.0_wp 
       npos    = 0
       nneg    = 0
       len_bnr = len( bnr, i4b )
       ! ===
       do indx = 1, len_bnr
          if ( bnr( indx:indx ) == "0" ) then
             nneg = nneg - 1
          else
             npos = npos + 1
          end if     
       end do
       ! ===
       mu = (npos + nneg)/len_bnr
       ! ===
    end function getMagnetization

    !==================================
    ! getDomainOfBasis
    !----------------------------------
    !
    subroutine getDomainOfBasis(Nqb, dn_vec)
       use my_prec, only: i4b
       implicit none
       ! ==================== 
       ! INPUT  data: 
       integer(i4b), intent(in) :: Nqb
       ! ====================
       ! OUTPUT data: 
       integer(i4b), intent(inout) :: dn_vec(:)
       !====================
       ! Local variables
       integer(i4b)     :: dimH
       integer(i4b)     :: indx 
       character(:), allocatable :: str
          dimH = 2**Nqb
          do indx = 0, dimH-1
             str = dec2bin(indx, Nqb)
             dn_vec(indx+1) = getDomainNumber(str)
             str = ''
          end do
    end subroutine
    
    !==================================
    ! getMagnetizationOfBasis
    !----------------------------------
    !
    subroutine getMagnetizationOfBasis(Nqb, mu_vec)
       use my_prec, only: i4b
       implicit none
       ! ==================== 
       ! INPUT  data: 
       integer(i4b), intent(in) :: Nqb
       ! ====================
       ! OUTPUT data: 
       integer(i4b), intent(inout) :: mu_vec(:)
       !====================
       ! Local variables
       integer(i4b)     :: dimH
       integer(i4b)     :: indx 
       character(:), allocatable :: str
          dimH = 2**Nqb
          do indx = 0, dimH-1
             str = dec2bin(indx, Nqb)
             mu_vec(indx+1) = getMagnetization(str)
             str = ''
          end do
    end subroutine getMagnetizationOfBasis 
    
    !==================================
    ! shift_Chain
    !----------------------------------
    !
    function nqb_shift_Matrix(Nqb, jndx) result(shift_M)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===
       integer(i4b), intent(in) :: Nqb, jndx
       ! === OUTPUT data ===
       real(wp), allocatable    :: shift_M(:,:)     
       ! === local variables ===
       real(wp), allocatable :: id(:,:)
       integer(i4b)          :: m1, m1p, m2, m2p, m3, m3p, m4, m4p
       integer(i4b)          :: n1, n1p, n2, n2p, n3, n3p, n4, n4p
       integer(i4b)          :: i,  k,   pf, dimH, dimI
          ! ======================
          dimH = 2**Nqb      ! dimension of Hilbert space
          dimI = 2**(jndx+1) ! dimension od Identity
          allocate(shift_M(dimH, dimH))
          allocate(id(2**(jndx-1), 2**(jndx-1)))
          shift_M  = 0.0_wp
          id       = 0.0_wp
          forall(i=1:2**(jndx-1)) id(i,i) = 1.0_wp ! load identity
          !=======================
          m1  =   1;              n1  =   m1
          m1p =   2**(jndx-1);    n1p =   m1p
          m2  =   2**(jndx-1)+1;  n2  = 2*2**(jndx-1)+1
          m2p = 2*2**(jndx-1);    n2p = 3*2**(jndx-1)
          m3  = 2*2**(jndx-1)+1;  n3  =   2**(jndx-1)+1
          m3p = 3*2**(jndx-1);    n3p = 2*2**(jndx-1)
          m4  = 3*2**(jndx-1)+1;  n4  = 3*2**(jndx-1)+1
          m4p = 4*2**(jndx-1);    n4p = 4*2**(jndx-1)
          !=======================
          pf  = 0  ! phase factor for construct the blocks  
          do k=1, 2**(Nqb-jndx-1)
             if(k .GT. 1) then
                pf = pf + 2**(jndx+1)
             end if
             shift_M(m1+pf:m1p+pf,n1+pf:n1p+pf) = id
             shift_M(m2+pf:m2p+pf,n2+pf:n2p+pf) = id
             shift_M(m3+pf:m3p+pf,n3+pf:n3p+pf) = id
             shift_M(m4+pf:m4p+pf,n4+pf:n4p+pf) = id
          end do
    end function
    
    !==========================
    ! applySwap
    !
    subroutine applySwap(j_qb, Nqb, Psi)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===
       integer(i4b), intent(in) :: j_qb, Nqb
       ! === OUTPUT data ===
       real(wp),target, intent(inout) :: Psi(2**Nqb)
       ! === Local variables 
       integer(i4b) :: k, dimB, pf, m, m1, n, n1
       !real(wp), pointer :: psi1(:), psi2(:), tmp(:)
       real(wp), allocatable :: tmp(:)
          ! ===
          dimB = 2**(j_qb - 1)
          !allocate(psi1(dimB),psi2(dimB),tmp(dimB))
          allocate(tmp(dimB))
          m =   dimB+1; m1 = 2*dimB
          n = 2*dimB+1; n1 = 3*dimB
          ! ===
          pf  = 0  ! phase factor for construct the blocks  
          do k=1, 2**(Nqb-j_qb-1)
             if(k .GT. 1) then
                pf = pf + 2**(j_qb+1)
             end if
             !psi1 => Psi(m+pf:m1+pf)
             !psi2 => Psi(n+pf:n1+pf)
             !=== swap psi1 and psi2 using p1
             !tmp  = psi1
             !psi1 = psi2
             !psi2 = tmp
             tmp = Psi(m+pf:m1+pf)
             Psi(m+pf:m1+pf) = Psi(n+pf:n1+pf)
             Psi(n+pf:n1+pf) = tmp
          end do
          deallocate(tmp)
    end subroutine
    
    !==========================
    ! applySx
    !
    subroutine applySx(j_qb, Nqb, Psi)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===
       integer(i4b), intent(in) ::j_qb, Nqb
       ! === OUTPUT data ===
       real(wp),target, intent(inout) :: Psi(2**Nqb)
       ! === Local variables 
       integer(i4b) :: i, k, dimB, pf, m, m1, n, n1
       !real(wp), pointer :: psi1(:), psi2(:), tmp(:)
       real(wp), allocatable :: tmp(:)
          ! ===
          dimB = 2**(j_qb - 1)
          !allocate(psi1(dimB),psi2(dimB),tmp(dimB))
          allocate(tmp(dimB))
          m = 1;      m1 =   dimB
          n = dimB+1; n1 = 2*dimB
          ! ===
          pf  = 0  ! phase factor for construct the blocks  
          do k=1, 2**(Nqb-j_qb)
             if(k .GT. 1) then
                pf = pf + 2**(j_qb)
             end if
             !psi1 => Psi(m+pf:m1+pf)
             !psi2 => Psi(n+pf:n1+pf)
             !!=== swap psi1 and psi2 using p1
             !tmp  = psi1
             !psi1 = psi2
             !psi2 = tmp
             tmp = Psi(m+pf:m1+pf)
             Psi(m+pf:m1+pf) = Psi(n+pf:n1+pf)
             Psi(n+pf:n1+pf) = tmp
          end do
          deallocate(tmp)
    end subroutine   

    !==========================
    ! apply_3qb_UO
    ! 3 qubit unitary operation...
    subroutine apply_3qb_UO(jth_qb, Nqb, Psi,Ncase)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===
       integer(i4b),    intent(in)    :: jth_qb, Nqb
       character( len = 1)            :: Ncase
       ! === OUTPUT data ===
       real(wp),target, intent(inout) :: Psi(2**Nqb)
       ! === Local variables         
       real(wp), pointer              :: b2(:), b3(:), b4(:)
       real(wp), pointer              :: b5(:), b6(:), b7(:)
       integer(i4b)                   :: dimB,  pf,    k
          ! ===
          dimB = 2**(jth_qb-2)    
          pf   = 0  
          !allocate(b2(dimB),b3(dimB),b4(dimB))
          !allocate(b5(dimB),b6(dimB),b7(dimB))
          ! ===
          do k=1, 2**(Nqb-jth_qb-1)
             if(k .GT. 1) then
                pf = pf + 2**(jth_qb+1)
             end if
             b2 => Psi(1*dimB+1+pf:2*dimB+pf)
             b3 => Psi(2*dimB+1+pf:3*dimB+pf)
             b4 => Psi(3*dimB+1+pf:4*dimB+pf)
             b5 => Psi(4*dimB+1+pf:5*dimB+pf)
             b6 => Psi(5*dimB+1+pf:6*dimB+pf)
             b7 => Psi(6*dimB+1+pf:7*dimB+pf)
             ! ===
             if(Ncase == "S") then
             b2 = (b2 - b4) / sqrt(2.0_wp)
             b3 = 0.0_wp
             b4 = b2 + 2*b4 / sqrt(2.0_wp)
             b5 = (b5 - b7) / sqrt(2.0_wp)
             b6 = 0.0_wp
             b7 = b5 + 2*b7 / sqrt(2.0_wp)
             else if((Ncase == "H") .OR. (Ncase == "C")) then
             b2 = (b2 + b4) / sqrt(2.0_wp)
             b3 = 0.0_wp
             b4 = b2 - 2*b4 / sqrt(2.0_wp)
             b5 = (b5 + b7) / sqrt(2.0_wp)
             b6 = 0.0_wp
             b7 = b5 - 2*b7 / sqrt(2.0_wp)
             else 
                print*,  "Error in Ncase"
                stop
             end if
          end do   
    end subroutine

    !=============================================
    ! applyProjector
    !
    function applyProjector(jth_qb, Pj, Nqb, Psi) result(newPsi)
       use my_prec, only: i4b, wp => dp
       implicit none 
       !                                INPUT data
       ! ========================================= 
       integer(i4b), intent(in)     :: jth_qb
       character(len=2), intent(in) :: Pj
       integer(i4b), intent(in)     :: Nqb
       real(wp),     intent(in)     :: Psi(:)

       !                               OUTPUT data
       ! =========================================
       real(wp), dimension(size(Psi)) :: newPsi

       !                           Local variables
       ! =========================================
       integer(i4b) :: dimB, pf, k
          ! ===
          newPsi = Psi
          dimB = 2**(jth_qb-2)
          pf   = 0
          do k = 1, 2**(Nqb-jth_qb-1)
             if(k .GT. 1) then
                pf = pf + 2**(jth_qb+1)
             end if
             ! === 
             if (Pj=='P0')     then
                       newPsi(1+pf:2*dimB+pf) = 0.0_wp
                newPsi(3*dimB+1+pf:5*dimB+pf) = 0.0_wp
                newPsi(6*dimB+1+pf:8*dimB+pf) = 0.0_wp
             elseif (Pj=='P1') then                
                newPsi(1*dimB+1+pf:7*dimB+pf) = 0.0_wp
             elseif (Pj=='P2') then                
                       newPsi(1+pf:1*dimB+pf) = 0.0_wp
                newPsi(2*dimB+1+pf:3*dimB+pf) = 0.0_wp
                newPsi(5*dimB+1+pf:6*dimB+pf) = 0.0_wp
                newPsi(7*dimB+1+pf:8*dimB+pf) = 0.0_wp
             elseif (Pj=='P3') then ! For quantum case
                newPsi(2*dimB+1+pf:3*dimB+pf) = 0.0_wp
                newPsi(5*dimB+1+pf:6*dimB+pf) = 0.0_wp
             else
                stop 'Choose a valid projector: P0, P1, P2 or P3'
             endif
          end do
    end function

    !==========================
    ! applyMeasurement
    !
    subroutine applyMeasurement(jth_qb, Mj, Nqb, Psi, Ncase)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===
       integer(i4b), intent(in)     :: jth_qb
       character(len=2), intent(in) :: Mj
       integer(i4b), intent(in)     :: Nqb
       character( len = 1)          :: Ncase
       ! === OUTPUT data
       real(wp), intent(inout) :: Psi(2**Nqb)
       ! === Local variables 
       integer(i4b) :: dimB 
       real(wp)     :: prob0, prob1, prob2, prob3, prob4
          ! ===
          dimB = 2**(jth_qb-2)
          ! ===
          if (Mj=='M0')     then
            Psi   = applyProjector(jth_qb, 'P0', Nqb, Psi)
            prob0 = norm2(Psi, 1)**2
            call applySx(jth_qb, Nqb, Psi)
            Psi   = Psi / sqrt(prob0) ! Normalize 
          elseif (Mj=='M1') then
            Psi   = applyProjector(jth_qb, 'P1', Nqb, Psi)
            prob1 = norm2(Psi, 1)**2
            Psi   = Psi / sqrt(prob1) ! Normalize 
          elseif (Mj=='M2') then
            Psi   = applyProjector(jth_qb, 'P2', Nqb, Psi)
            Psi   = Psi / sqrt(2.0)
            prob2 = norm2(Psi, 1)**2
            Psi   = Psi / sqrt(prob2) ! Normalize 
          elseif (Mj=='M3') then
            Psi   = applyProjector(jth_qb, 'P2', Nqb, Psi)
            call applySx(jth_qb, Nqb, Psi)
            Psi   = Psi / sqrt(2.0)
            prob3 = norm2(Psi, 1)**2
            Psi   = Psi / sqrt(prob3) ! Normalize 
          elseif (Mj=='M4') then !=== quantum measurement
            Psi   = applyProjector(jth_qb, 'P3', Nqb, Psi)
            call apply_3qb_UO(jth_qb, Nqb, Psi,Ncase)
            prob4 = norm2(Psi, 1)**2
            Psi   = Psi / sqrt(prob4) ! Normalize 
          else
            stop 'Choose a valid measurement: M0, M1, M2, M3 or M4 '
          endif
    end subroutine

    ! =======================
    ! selectQubit
    !
    subroutine selectQubit(jqb,modSel,Nqb)
       use my_prec, only: i4b, wp => dp
       implicit none 

       integer(i4b), intent(in out) :: jqb
       integer(i4b), intent(in)     :: modSel, Nqb
       real(wp)                     :: x

       if (modSel == 0) then      ! random selection
          call random_number(x)
          jqb= 1 + int(x*Nqb)
       else                       ! sequential selection
         if (jqb > 0) then
           select case (modSel)
           case (1)
             jqb= jqb + 1
             if (jqb > Nqb) jqb= 1
           case (2)
             jqb= jqb + 2
             if (jqb > Nqb) then
               jqb= jqb - Nqb
               if (jqb == 1) jqb= 2
             end if
           case (3)
             jqb= jqb + 3
             if (jqb > Nqb) jqb= jqb - Nqb
           end select
         else                      ! initialize sequence
           jqb= 1
         end if
       end if
    end subroutine

    ! =====================================================
    ! Apply boundary condition at the beginning 
    !
    subroutine applyBoundaryConditions_AtTheBeginning( Nqb, jqb, jndx, ket )
       implicit none 
       integer( i4b ), intent( in     ) :: Nqb, jqb
       integer( i4b ), intent( in out ) :: jndx
       real   ( wp  ), intent( in out ) :: ket(:)

       integer( i4b )                   :: j

         if ( jqb == 1 ) then
           do j = Nqb-1, 1, -1                ! Shift N --> 1
             call applySwap( j, Nqb, ket )
           enddo
           jndx = jqb + 1
         else if ( jqb == Nqb ) then          ! Shift N <-- 1
           do j = 1, Nqb-1
             call applySwap( j, Nqb, ket )
           enddo
           jndx = jqb - 1
         else
           jndx = jqb    ! The elem. operation must be applied to qubit jndx
         endif

    end subroutine

    ! =====================================================
    ! Apply boundary condition at the end
    !
    subroutine applyBoundaryConditions_AtTheEnd( Nqb, jqb, ket )
       implicit none 
       integer( i4b ), intent( in )     :: Nqb, jqb
       real   ( wp  ), intent( in out ) :: ket(:)

       integer( i4b )                   :: j

         if ( jqb == 1 ) then
           do j = 1, Nqb-1                     ! Shift:  N <-- 1
             call applySwap( j, Nqb, ket )
           enddo
         else if ( jqb == Nqb ) then
           do j = Nqb-1, 1, -1                 ! Shift:  N --> 1
             call applySwap( j, Nqb, ket )
           enddo
         endif

    end subroutine        

    ! ===============================================================
    ! Return the measurements of "domains", "magnetization2" and 
    ! "coherence" evaluated at time "ntime", usinng the ket Psi...
    ! 
    !subroutine get_MeasuresDependent_of_Psi(ntime, domains, mu2, l1, Psi)
    !   implicit none

    !end subroutine

    ! =======================
    ! selectRandomQubit
    !
    function selectRandomQubit(Nqb) result(rndX)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===      
       integer(i4b), intent(in) :: Nqb
       ! === OUTPUT data ===
       integer(i4b)             :: rndX
       ! === Local variable 
       real(wp)     :: arr
       integer(i4b) :: n, m
          ! ===
          n = 1
          m = Nqb
          !call random_seed()
          call random_number(arr)
          rndX = n + floor((m+1-n)*arr)
    end function

    SUBROUTINE FindInVector(n,TF,npos,pos)
       ! Inlet variables
       INTEGER,INTENT(IN) :: n      ! Dimension of logical vector
       LOGICAL,INTENT(IN) :: TF(n)  ! Logical vector (True or False)
       ! Outlet variables
       INTEGER npos                 ! number of "true" conditions
       INTEGER pos(n)               ! position of "true" conditions
       ! Internal variables
       INTEGER i                    ! counter
       INTEGER v(n)                 ! vector of all positions
          pos = 0                      ! Initialize pos (all elements equal to zero)
          FORALL(i=1:n)   v(i) = i     ! Enumerate all positions
          npos = COUNT(TF)             ! Count the elements of TF that are .True.
          pos(1:npos) = pack(v, TF)    ! With Pack function, verify position of .True. elements

    ENDSUBROUTINE FindInVector

    ! =====================================================
    ! l1_norm_for_Psi :
    ! This function compute the sum of the absolute values
    ! of the off-diagonal terms of the operator |Psi><Psi|
    ! -----------------------------------------------------
    function l1_norm_of_Psi(Psi) result(coherence)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===   
       real(wp), intent(in)  :: Psi(:)
       ! === OUTPUT data ===
       real(wp)              :: coherence
       ! === Loal variables ===
       real(wp), allocatable :: nonZero_Values(:)
       integer(i4b) :: num_of_nonZeros, dim_nonZero_Values
       integer(i4b) :: jndx
       ! ====================
          num_of_nonZeros = count(Psi/=0.0_wp)
          coherence = 0.0_wp
       ! ====================   
          if(num_of_nonZeros==0)              then
             stop 'Invalid ket vector |Psi>=(0,...,0) '     
          else if(num_of_nonZeros==1)         then
             coherence = 0.0_wp
          else if(num_of_nonZeros==size(Psi)) then ! dense ket vector
             do jndx = 1, num_of_nonZeros-1
                coherence = coherence + sum(abs(Psi(jndx+1:)*Psi(jndx)))
             enddo 
             coherence = 2*coherence
          else                                     ! for sparse ket vector
             allocate(nonZero_Values(num_of_nonZeros))
             nonZero_Values = pack(Psi, Psi/=0.0_wp)
             do jndx = 1, num_of_nonZeros-1
                coherence = coherence + &
               &sum(abs(nonZero_Values(jndx+1:)*nonZero_Values(jndx)))
             enddo 
             coherence = 2*coherence  
          endif
    end function

    ! =====================================================
    ! Purity_Psi :
    ! This function compute the "purity" 
    ! -----------------------------------------------------
    function Purity_Psi(Psi) result( coherence )
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===   
       real(wp), intent(in)  :: Psi(:)
       ! === OUTPUT data ===
       real(wp)              :: coherence
       ! === Loal variables ===
       real(wp), allocatable :: nonZero_Values(:)
       integer(i4b) :: num_of_nonZeros
       integer(i4b) :: jndx
       ! ====================
          num_of_nonZeros = count(Psi/=0.0_wp)
          coherence       = 0.0_wp
       ! ====================   
          if(num_of_nonZeros==0)              then
             stop 'Invalid ket vector |Psi>=(0,...,0) '     
          else if(num_of_nonZeros==1)         then
             coherence = 1.0_wp
          else if(num_of_nonZeros==size(Psi)) then ! dense ket vector
             do jndx = 1, num_of_nonZeros-1
                coherence = coherence + sum( Psi * Psi( jndx ) )
             enddo 
          else                                     ! for sparse ket vector
             allocate(nonZero_Values(num_of_nonZeros))
             nonZero_Values = pack(Psi, Psi/=0.0_wp)
             do jndx = 1, num_of_nonZeros-1
                coherence = coherence + &
                sum( nonZero_Values * nonZero_Values( jndx ) )
             enddo 
          endif
    end function

    ! ===========================================
    ! domains_of_Psi :
    ! 
    function domains_of_Psi(Psi, domain_Basis) result(dom)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===   
       real(wp), intent(in)     :: Psi(:)
       integer(i4b), intent(in) :: domain_Basis(:) 
       ! === OUTPUT data ===
       real(wp) :: dom
       ! === Local variables ===
       real(wp), allocatable :: nonZero_values(:)
       real(wp), allocatable :: domain_subset(:)
       integer(i4b)          :: nonZeros
       ! =======================
          nonzeros = count(Psi/=0.0_wp)
          allocate(nonZero_values(nonZeros))
          allocate( domain_subset(nonZeros))
       ! =======================
          nonZero_Values = pack(Psi, Psi/=0.0_wp)
          domain_subset  = pack(domain_Basis, Psi/=0.0_wp)
       ! =======================
          nonZero_Values = nonZero_Values*nonZero_Values
          dom = dot_product(nonZero_Values, domain_subset)   
    end function        

    ! ===========================================
    ! magnetization_of_Psi :
    ! 
    function magnetization_of_Psi(Psi, mu_Basis) result(mu)
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===   
       real(wp), intent(in)     :: Psi(:)
       integer(i4b), intent(in) :: mu_Basis(:) 
       ! === OUTPUT data ===
       real(wp)                 :: mu
       ! === Local variables ===
       real(wp), allocatable :: nonZero_values(:)
       real(wp), allocatable :: mu_subset(:)
       integer(i4b)          :: nonZeros
       !! =======================
       !   nonzeros = count(Psi/=0.0_wp)
       !   allocate(nonZero_values(nonZeros))
       !   allocate( mu_subset(nonZeros))
       !! =======================
       !   nonZero_Values = pack(Psi,      Psi/=0.0_wp)
       !   mu_subset      = pack(mu_Basis, Psi/=0.0_wp)
       !! =======================
       !   nonZero_Values = nonZero_Values*nonZero_Values
       !   mu = dot_product(nonZero_Values, mu_subset)   
       nonZero_Values = Psi
       where ( nonZero_Values /= 0.0_wp )
          nonZero_Values = nonZero_Values * nonZero_Values
          nonZero_Values = nonZero_Values * mu_Basis
       end where
       ! =======================================
         mu = sum( pack( nonZero_Values, nonZero_Values /= 0.0_wp ) )
       ! =======================================
    end function magnetization_of_Psi   


    ! ===========================================
    ! magnetization2_of_Psi :
    ! 
    function magnetization2_of_Psi(Psi, mu_Basis) result( mu2 )
       use my_prec, only: i4b, wp => dp
       implicit none 
       ! === INPUT data ===   
       real(wp), intent(in)     :: Psi( : )
       integer(i4b), intent(in) :: mu_Basis( : ) 
       ! === OUTPUT data ===
       real(wp)                 :: mu2
       ! === Local variables ===
       real(wp),     allocatable :: nonZero_values( : )
       integer(i4b), allocatable :: mu_subset( : )
       integer(i4b)          :: nonZeros
 
       nonZero_Values = Psi
       mu_subset      = mu_Basis
       where ( nonZero_Values /= 0.0_wp )
          nonZero_Values = nonZero_Values * nonZero_Values
          mu_subset      =      mu_subset * mu_subset
          nonZero_Values = nonZero_Values * mu_subset
       end where
       ! =======================================
         mu2 = sum( pack( nonZero_Values, nonZero_Values /= 0.0_wp ) )
       ! =======================================
    end function magnetization2_of_Psi 

    ! =====================================================
    ! rperm :
    ! Random permutation of an array of integers : (1,...,N) 
    !
    subroutine rperm(N, p)
      implicit none
      ! === input and output variables ===
      integer(kind=i4b), intent(in)                :: N
      integer(kind=i4b), dimension(:), intent(out) :: p
      ! === local variables ===
      integer(kind=i4b)             :: i
      integer(kind=i4b)             :: k, j, ipj, itemp, m
      real(kind=wp), dimension(100) :: u

      p = (/ (i, i=1,N) /)

      ! Generate up to 100 U(0,1) numbers at a time.
      do i=1,N,100
        m = min(N-i+1, 100)
        call random_number(u)
        do j=1,m
          ipj    = i+j-1
          k      = int(u(j)*(N-ipj+1)) + ipj
          itemp  = p(ipj)
          p(ipj) = p(k)
          p(k)   = itemp
        end do
      end do
      return

    end subroutine rperm 

    ! =====================================================
    ! rnd_perm_of_vec :
    ! Random permutation of a binary number
    !  
    subroutine rnd_perm_of_bnry( bnry )
      implicit none
      ! === input and output variables ===
      character(len=*), intent( in out ) :: bnry
      ! === local variables ===
      integer(kind=i4b)             :: len_p 
      character(len=len(bnry))      :: tmp
      integer(kind=i4b)             :: p( len(bnry) )
      integer(kind=i4b)             :: i
      ! =================================================
        tmp   = bnry
        len_p = len( bnry )

        call rperm( len_p, p )

        do i = 1, len_p
           bnry( i:i ) = tmp( p(i):p(i) )
        end do
      
      return
    end subroutine rnd_perm_of_bnry


    ! ===============================================================
    ! apply_rnd_projection :
    ! ---------------------------------------------------------------
    ! 
    subroutine apply_rnd_projection( Psi )
       implicit none
       ! ======================================= Input-Output data
       real( wp ), intent ( in out ) :: Psi( : )      
       ! ======================================= Local variables
       real( wp )    :: Prb ( size( Psi )     )  
       !real( wp )    :: bins( size( Psi ) + 1 )
       real( wp )    :: bin1, bin2
       real( wp )    :: rnd_X
       integer( i4b) :: j, k

       Prb = Psi ** 2 ! Prb = tr[|Psi><Psi|] = (p0,...,pN)
                      ! pj is the probability that the system is
                      ! found at the j-th configuration
       !bins( 1 ) = 0.0
       !do j = 2, size( bins )
       !   bins( j ) = bins( j - 1 ) + Prb( j-1 ) 
       !end do

       call random_number( rnd_X ) ! randon real in [0,1)
       bin1 = 0.0_wp
       bin2 = 0.0_wp
       do k = 1, size( Prb )
          bin2 = bin1 + Prb( k ) 
          if ( bin1 <= rnd_X .AND. rnd_X < bin2 ) then
             Psi( : ) = 0.0
             Psi( k ) = 1.0
             return
          end if
          bin1 = bin2
       end do
    end subroutine apply_rnd_projection

 ! ===========================================================================
 ! 
 !  dma : # of domains
 !  mu2 : square of magnetization
 !   li : "l1 norm" or coherence 
 !
 subroutine get_MeasuresDependent_of_Psi( dma, mu2, Pe, l1, Psi,             &
                                          domain_Basis, mu_Basis )
    implicit none
    real( wp ),     intent( in     ) :: Psi( : )
    real( wp ),     intent( in out ) :: dma, mu2, l1 ,Pe
    integer( i4b ), intent( in     ) :: domain_Basis( : ), mu_Basis( : )

     dma  = dma  +        domains_of_Psi( Psi, domain_Basis )
     mu2  = mu2  + magnetization2_of_Psi( Psi, mu_Basis     )
     l1   = l1   +        l1_norm_of_Psi( Psi               )
     Pe   = Pe + abs( Psi( 1 ) )**2 + abs( Psi( size(Psi) )  )**2
     
 end subroutine


 ! ===========================================================================
 !                                                       Time evolution of Psi
 !
 !          Input :
 !        Ket_Psi : initial state presviously set to random or fix
 !
 !         OUTPUT :
 !        domains : vector containing # of domain for each evolution's time
 ! magnetization2 : vector containing the value of mu^2 for each evolution's time 
 !      coherence : vector containing ...
 !            Rho : sparse matrix with the elements of density matrix
 !
 !subroutine timeEvolution_of_Psi( Nqb    , equireached, modeSelection, sumrho  ,&
 !                                 maxTime, rateProj   , domain_Basis , mu_Basis,&
 !                                 Psi    , dma        , mu2          , l1n     ,&
 !                                 rndUkF , ProbabilityDistribution )

 subroutine timeEvolution_of_Psi( Nqb    , equireached, modeSelection,          &
                                  maxTime, rateProj   , domain_Basis , mu_Basis,&
                                  Psi    , dma        , mu2          , l1n     ,&
                                  Pe  , &
                                  rndUkF , ProbabilityDistribution, Ncase  )

    implicit none
    integer( i4b ),     intent( in     ) :: Nqb, modeSelection, maxTime,       &
                                            domain_Basis(:)   , mu_Basis(:)    
    integer( i4b ),     intent( in out ) :: equireached(:)
    real   ( wp  ),     intent( in out ) :: Psi(:) , dma(:), mu2(:), l1n(:),   &
                                            Pe(:)  , rateProj !, sumrho
    real   ( wp  ),     intent( in out ) :: ProbabilityDistribution(:,:)
    integer( i4b ),     intent( in     ) :: rndUKF(:) 
   !type(sparseMatrix), intent( in out ) :: ro(:)

   !type(sparseMatrix) :: tmpRho1, tmpRho2 
    integer( i4b )     :: dimH, iqb, indx , time_step, mc_time_step, equiinc
    integer( i4b )     :: randomUpdatesKeptFixed(Nqb)
    real   ( wp  )     :: rnd, prb
    character( len = 1)            :: Ncase
    

   dimH    = 2**Nqb 
   equiinc = 1            ! equilibrium not reached yet, when reached
                          ! equireached is incremented and equiinc set to zero


   !                                                       start time evolution
   ! --------------------------------------------------------------------------
   do time_step= 1, maxTime 
     if (equiinc == 1) then                    ! otherwise no further evolution

       iqb= 0
       do mc_time_step= 1, Nqb

         if (modeSelection == 4) then
            iqb = rndUKF( mc_time_step )
         else    
            call selectQubit(iqb,modeSelection,Nqb) ! to apply elem. operation
                                                    ! iqb=0 to initialize 
!           if (realization == 1 .and. time_step == 1) write(6,'(a,i5)') '# ',iqb
 
         end if

         !                               apply swaps of iqb points at boundary
         ! ------------------------------------------------------------------- 
         call applyBoundaryConditions_AtTheBeginning( Nqb, iqb, indx, Psi ) 

                          ! The elem. operation must be applied to qubit indx

         !                                  apply elementary quantum operation
         ! -------------------------------------------------------------------
         prb = norm2( applyProjector( indx, 'P0', Nqb, Psi) ) ** 2

         call random_number( rnd )
         if ( rnd < prb ) then
           call applyMeasurement( indx, 'M0', Nqb, Psi, Ncase )
         else
           call applyMeasurement( indx, 'M4', Nqb, Psi, Ncase )
         end if

         !                                              undo swaps if necessary
         ! --------------------------------------------------------------------
         call applyBoundaryConditions_AtTheEnd( Nqb, iqb, Psi )

         !                                   eventually apply basis-measurement
         ! --------------------------------------------------------------------
         call random_number( rnd )
         if ( rnd < rateProj ) call apply_rnd_projection( Psi )

       enddo ! ------------------------------------------------- MCTS completed

!      call vec_To_sparseMatrix ( tmpRho1, Psi )
     end if  ! ------------------------ close condition for equilibrium reached

!    ro( time_step ) = sp_Plus ( ro(time_step) , tmpRho1 )

     !                                       measures dependent of Psi only
     ! ------------------------------------------------------------------------
     call get_MeasuresDependent_of_Psi( dma(time_step),                    &
                                        mu2(time_step), Pe(time_step) ,    &
                                        l1n(time_step), Psi,               &
                                        domain_Basis  , mu_Basis )
     ! save only the probibilities with two domains and equilibrium state                        
     ProbabilityDistribution(1,time_step) =                                &
                           ProbabilityDistribution(1,time_step) + Psi(1)**2
     
     ProbabilityDistribution(Nqb**2-Nqb+2,time_step) =                     &
             ProbabilityDistribution(Nqb**2-Nqb+2,time_step) + Psi(dimH)**2

     ProbabilityDistribution(2:Nqb**2-Nqb+1, time_step) =                  &
                       ProbabilityDistribution(2:Nqb**2-Nqb+1, time_step)  &
                                          + pack(Psi**2,domain_Basis == 2)
  
     if ( sum( abs( Psi(2:dimH-1) ) ) < 1.0e-20) then
       equireached( time_step ) = equireached( time_step ) + equiinc
       equiinc = 0
     end if
!    sumrho = sumrho + sum( ro( time_step )%row )
   enddo     ! ------------------------------------------- time evolution ended
     
 end subroutine


end module
