program main
    ! ======================= 
    ! load modules 
    !
    use my_prec, only: i4b, wp => dp
    use Lib
    use sparseMatrix_Class
    implicit none
    
    ! ======================= 
    !    load variables 
    !
    integer(i4b), parameter :: Nqb=3, dimH=2**Nqb
    integer(i4b) :: dcml, i, dnum, m, dimM, j, k, pf
    character(len=Nqb)    :: bnr_config = '001', bnry
    real(wp), target, dimension(dimH) :: ket_Psi
    real(wp), target, dimension(dimH) :: ket_Psi1
    real(wp), target, dimension(dimH) :: ket_Psi2
    !integer(i4b), dimension(dimH) :: dom_basis
    real(wp),     allocatable     :: id(:,:), sw(:,:)
    character(len=20)             :: fmtM, fmtV
    real(wp), pointer             :: a(:), b(:), c(:)
    !integer(i4b) :: m1,m1p,m2,m2p,m3,m3p,m4,m4p
    !integer(i4b) :: n1,n1p,n2,n2p,n3,n3p,n4,n4p
    integer(i4b) :: rndInt(1000)
    character(len=Nqb), dimension(23) ::vec_bnry
    integer(i4b), allocatable :: rnd_perm(:)
    integer(i4b) :: len_rnd_perm

    type ( sparseVector ) :: spVec 
    type ( sparseMatrix ) :: spMat1, spMat2, spMat12
    

    !print*, '================================  '
    !print*, ' sparse vector and sparse matrix '
    !!print*, ' spVec = sp_Zero, makes a zero vector '
    !!print*, spVec%getColumn(), spVec%getValues() 
    !print*, ' spVec = sp_init( col, val ), constructor '
    !spVec  = sp_init ( [ 0 ], [ 0.0_wp ] )
    !print*, spVec%getColumn(), spVec%g etValues() 
    print*, ' ============================== '
    print*, ' spMat = '
    spMat1 = sp_init( [1,0], [1], [1.0_wp] )
    spMat2 = sp_init( [1,0], [1], [1.0_wp] )
    !print*, ' column = ', spVec%getColumn( )
    !print*, ' values = ', spVec%getValues( )
    print*, ' spMat1 = '
    print*, ' row = ', spMat1%getRow()
    print*, ' col = ', spMat1%getColumn()
    print*, ' col = ', spMat1%getValues()
    print*, ' spMat2 = '
    print*, ' row = ', spMat2%getRow()
    print*, ' col = ', spMat2%getColumn()
    print*, ' col = ', spMat2%getValues()
    !print*, ' spMat12 = sp_Zero, makes a zero sparse matrix '
    spMat12 = sp_Zero()
    !print*, ' row = ', spMat12%getRow()
    !print*, ' col = ', spMat12%getColumn()
    !print*, ' col = ', spMat12%getValues()
    print*, ' spMat12 = spMat1 + spMat2 '
    spMat12 = sp_Plus( spMat1, spMat2 )
    print*, ' row = ', spMat12%getRow()
    print*, ' col = ', spMat12%getColumn()
    print*, ' col = ', spMat12%getValues()
    print*, ' ============================== '
    print*, ' copy spM12 to spM1 '
    call spCopy_A_To_B( spMat12, spMat1 )
    print*, ' row = ', spMat1%getRow()
    print*, ' col = ', spMat1%getColumn()
    print*, ' col = ', spMat1%getValues()
    print*, ' spMat12 = spMat1 + spMat2 '
    spMat12 = sp_Plus( spMat1, spMat2 )
    print*, ' row = ', spMat12%getRow()
    print*, ' col = ', spMat12%getColumn()
    print*, ' col = ', spMat12%getValues()
    !print*, ' clean spMat1 and spMat12 to zero'
    !spMat12 = sp_Zero()
    !call spCopy_A_To_B( spMat12, spMat1 )
    !print*, ' spMat12 = sp_Zero() + spMat2'
    !spMat12 = sp_Plus( spMat1, spMat2 )
    !print*, ' row = ', spMat12%getRow()
    !print*, ' col = ', spMat12%getColumn()
    !print*, ' col = ', spMat12%getValues()
    !print*, '================================= '

    !========================
    ! Here start the main program...
    !
    print*, '========================'
    print*, 'Print some initial data'
    print*, 'The number of qubits are Nqb=', Nqb
    print*, 'Dimension of the Hilbert space', dimH 
    print*, 'Initial configuration bnr=   ', bnr_config
    print*, '========================'

    write(fmtV,'(A,G0,A)') '(',SIZE(ket_Psi),'F7.3)' 


    !vec_bnry(1)  ='0000011111'
    !vec_bnry(2)  ='0000101111'
    !vec_bnry(3)  ='0001001111'
    !vec_bnry(4)  ='0010001111'
    !vec_bnry(5)  ='0100001111'
    !vec_bnry(6)  ='0000110111'
    !vec_bnry(7)  ='0001010111'
    !vec_bnry(8)  ='0010010111'
    !vec_bnry(9)  ='0100010111'
    !vec_bnry(10) ='0000111011'
    !vec_bnry(11) ='0001100111'
    !vec_bnry(12) ='0010100111'
    !vec_bnry(13) ='0100100111'
    !vec_bnry(14) ='0000111101'
    !vec_bnry(15) ='0001101011'
    !vec_bnry(16) ='0011000111'
    !vec_bnry(17) ='0101000111'
    !vec_bnry(18) ='0001110011'
    !vec_bnry(19) ='0011001011'
    !vec_bnry(20) ='0101001011'
    !vec_bnry(21) ='0011010011'
    !vec_bnry(22) ='0101010011'
    !vec_bnry(23) ='0101010101'
    !do j = 1, 23
    !   print *,'==========================='
    !   print *,' Shift the elements of bnry'
    !   print *,' bnry = ', vec_bnry(j)
    !   bnry = vec_bnry(j)
    !   m    = 0
    !   do
    !      do i = 1, Nqb-1
    !         call bin2vec( bnry, ket_Psi )
    !         call applySwap( i, Nqb, ket_Psi )
    !         call vec2bin( ket_Psi, bnry )
    !      end do
    !      write ( *, '(6X,A)' ) ' = '//bnry
    !      if ( bnry == vec_bnry(j) ) exit
    !      m = m + 1
    !   end do
    !   bnry=''
    !   print '(A,I2)',' number of shift operations', m
    !   print *,'==========================='
    !end do
    
    
    print *,'======================================='
    print *,' random permutation of a integer vector'
    bnry = '0000011111'
    print *,' bnry = ', bnry
    call rnd_perm_of_bnry( bnry)
    print *,' bnry = ', bnry
    !len_rnd_perm = 10
    !allocate ( rnd_perm( len_rnd_perm ) )
    !rnd_perm = [0,0,0,0,0,1,1,1,1,1]
    !print '(A,10I2)',' vec = ',rnd_perm(:)
    !call rnd_perm_of_vec( rnd_perm )
    !print '(A,10I2)','     = ',rnd_perm(:)

    !ket_Psi = 0.0_wp
    !
    !dcml = bin2dec(bnr_config)
    !print*, 'decimal notation of bnr :', dcml

    !print*, 'binary notation of decimal number : ', dec2bin(dcml, Nqb)    
    !allocate(ket_Psi(dimH))

    !call bin2vec(bnr_config, ket_Psi)
    !!ket_Psi=[(i,i=1,dimH)]
    !!ket_Psi1 = ket_Psi
    !!ket_Psi2 = ket_Psi 
    !write(fmtV,'(A,I5,A)') '(',SIZE(ket_Psi),'F7.3)' 
    !!print*, 'vector representation of bnr : '
    !write(*,fmtV) ket_Psi(:)
    !write(*,*) ' ====================== '
    !write(*,*) '                        '
    !print *, ' |Psi> to spMat '
    !call vec_To_sparseMatrix( spMat1, ket_Psi ) 
    !print*, ' row = ', spMat1%getRow()
    !print*, ' col = ', spMat1%getColumn()
    !print*, ' col = ', spMat1%getValues()
    !write(*,*) ' ====================== '
    !write(*,*) '                        '

    !call vec2bin(ket_Psi, bnry)
    !print*, ' '
    !print*, ' the binary representation of ket_Psi is : ',  bnry
    !
    !dnum = getDomainNumber(bnry)
    !print*, ' '
    !print*, 'the number of domain for bnr is : ' , dnum

    !call getDomainOfBasis(Nqb, dom_basis)
    !print*, ' '
    !do i=1, dimH
    !   print'(A,2X,I2)',dec2bin(i-1, Nqb), dom_basis(i)
    !end do
    

    !allocate(sw(dimH,dimH))
    !sw = 0
    !print*,' '
    !print*,'init configurat : ', bnr_config
    !print*,' '

    !do j = 1, Nqb-1
    !   !sw = nqb_shift_Matrix(Nqb, j)
    !   !write(fmtM,'(A,I5,A)') '(',dimH,'F4.1)'
    !   !print*, ' '
    !   !write(*,fmtM) sw(:,:)
    !   !print*, ' '
    !   call applySwap(j, Nqb, ket_Psi)

    !   !ket_Psi = MATMUL(sw,ket_Psi)
    !   call vec2bin(ket_Psi, bnry)
    !   print*, ' '
    !   print*, ' swap operation : ',  bnry
    !   !write(*,fmtV) ket_Psi(:)
    !end do

    !do j = 1, Nqb
    !   call applySx(j, Nqb, ket_Psi)
    !   call vec2bin(ket_Psi, bnry)
    !   print*, ' '
    !   print*, ' Sx   operation : ',  bnry
    !   !write(*,fmtV) ket_Psi(:)
    !end do

    !write(*,fmtV) ket_Psi(:)
    !call applyProjector(3,'P0',Nqb,ket_Psi)
    !write(*,fmtV) ket_Psi(:)
    !print*,' '
    !write(*,fmtV) ket_Psi1(:)
    !call applyProjector(3,'P1',Nqb,ket_Psi1)
    !write(*,fmtV) ket_Psi1(:)
    !print*,' '
    !write(*,fmtV) ket_Psi2(:)
    !call applyProjector(3,'P2',Nqb,ket_Psi2)
    !write(*,fmtV) ket_Psi2(:)

    !bnry = '000'
    !call bin2vec(bnry, ket_Psi)
    !print*,'init configurat : ', bnry
    !write(*,fmtV) ket_Psi(:)
    !call applyMeasurement(2, 'M1', Nqb, ket_Psi)
    !call vec2bin(ket_Psi, bnry)
    !print*, 'measurement M0 :', bnry
    !write(*,fmtV) ket_Psi(:)

    write(*,*) ' ====================== '  
    write(*,*) ' test projector         '
    write(*,*) ' initial state |Psi> = (1,...,1)/sqrt(8) '
    ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)]   
    write(*,fmtV) ket_Psi(:)
    write(*,*) ' apply rnd projection   '
    call apply_rnd_projection( ket_Psi )
    write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    write(*,*) ' ====================== '  

    !ket_Psi = applyProjector(2,'P0',Nqb,ket_Psi)
    !!call applyHadamard(3, Nqb, ket_Psi)
    !!call applyMeasurement(2, 'M0', Nqb, ket_Psi)
    !write(*,fmtV) ket_Psi(:)

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !ket_Psi = applyProjector(2,'P1',Nqb,ket_Psi)
    !write(*,fmtV) ket_Psi(:)

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !ket_Psi = applyProjector(2,'P2',Nqb,ket_Psi)
    !write(*,fmtV) ket_Psi(:)

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !ket_Psi = applyProjector(2,'P3',Nqb,ket_Psi)
    !write(*,fmtV) ket_Psi(:)

    !write(*,*) ' ====================== '

    !write(*,*) ' ====================== '  
    !write(*,*) ' test measurement       '
    !write(*,*) ' |Psi> = (1,...,1)/sqrt(8)'
    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)]   
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2

    !write(*,*) ' ====================== '
    !call applyMeasurement(2,'M0',Nqb,ket_Psi)
    !write(*,*) ' apply M0|Psi> = '
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    !write(*,*) ' '

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !call applyMeasurement(2,'M1',Nqb,ket_Psi)
    !write(*,*) ' apply M1|Psi> = '
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    !write(*,*) ' '

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !call applyMeasurement(2,'M2',Nqb,ket_Psi)
    !write(*,*) ' apply M2|Psi> = '
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    !write(*,*) ' '

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !call applyMeasurement(2,'M3',Nqb,ket_Psi)
    !write(*,*) ' apply M3|Psi> = '
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    !write(*,*) ' '

    !ket_Psi=[(1.0/sqrt(8.0),i=1,dimH)] 
    !call applyMeasurement(2,'M4',Nqb,ket_Psi)
    !write(*,*) ' apply M4|Psi> = '
    !write(*,fmtV) ket_Psi(:)
    !print *,  ' <Psi|Psi> = ', norm2(ket_Psi)**2
    !write(*,*) ' '
    !write(*,*) ' ====================== '


    !do i = 1, 1000
    !   rndInt(i) = selectRandomQubit(Nqb)
    !end do
    !write(*,'(1000I3)') rndInt(:)


    !=== Make |Psi >< Psi|
    !print*, ' '
    !print'(16F4.1)', spread(ket_Psi, 2, 1)
    !print'(F4.1)',   spread(ket_Psi, 1, 1)
    !print*,'The product |Psi><Psi| = '
    !print'(16F4.1)', matmul(spread(ket_Psi, 2, 1), spread(ket_Psi, 1, 1))
end program 
