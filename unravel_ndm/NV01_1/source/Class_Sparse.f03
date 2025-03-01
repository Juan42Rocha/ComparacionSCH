module Class_Sparse
   use my_prec, only: i4b, wp => dp
   implicit none

   private ! === Make Module-entities "private" by default.

   type, public :: Triplet ! DT explicity declared "public".
           !private ! === Make internal data "private" by default.
           integer(i4b) :: rowIndx
           integer(i4b) :: colIndx
           real(wp)     :: values
           contains 
           private  ! === Make "methods" private by default.
           procedure, public :: getRow     => getRowTriplet
           procedure, public :: getColumn  => getColumnTriplet
           procedure, public :: getValues  => getValuesTriplet
           procedure, public :: setRow     => setRowTriplet
           procedure, public :: setColumn  => setColumnTriplet
           procedure, public :: setValues  => setValuesTriplet
           procedure, public :: IsDiagonal => IsDiagonalTriplet
   end type Triplet

   type, public :: TripletList ! DT explicity declared "public".
          type ( Triplet ), allocatable :: myList( : )
   end type TripletList

   type, public :: sparseVector ! DT explicity declared "public"
          integer ( i4b ), allocatable :: column( : )
          real    (  wp ), allocatable :: values( : )
   end type sparseVector 
 
   type, public, extends( sparseVector ) :: sparseMatrix ! DT explicity declared "public"
          integer ( i4b ), allocatable ::    row( : )
   end type sparseMatrix

   public :: lisTriplet_plus_lisTriplet
   public :: count_coincidences, getIndex_Of_Coincidences
   public :: vec_To_lisTriplet, getTrace_Trp, getPurity_Trp
   public :: l1_norm_Trp, domains_Trp
   public :: sparseVector_plus_sparseVector 
   public :: sparseMat_plus_sparseMat
   public :: getTrace_spM, getCoherence_spM
   !interface IsDiagonal
   !        module procedure IsDiagonalTriplet
   !end interface IsDiagonal

   contains
      elemental function getRowTriplet (this)   ! Accessor-method (GETter)
         class (Triplet), intent (in) :: this 
         integer (i4b) :: getRowTriplet          
            getRowTriplet = this%rowIndx        
      end function getRowTriplet

      elemental function getColumnTriplet (this) ! Accessor-method (GETter)
         class (Triplet), intent (in) :: this
         integer (i4b) :: getColumnTriplet 
            getColumnTriplet = this%colIndx     
      end function

      elemental function getValuesTriplet (this) ! Accessor-method (GETter)
         class (Triplet), intent (in) :: this
         real (wp) :: getValuesTriplet         
            getValuesTriplet = this%values     
      end function getValuesTriplet 

      elemental subroutine setRowTriplet (this, newRow)       ! Accessor-method (SETter)
         class (Triplet), intent (in out) :: this          
         integer (i4b),   intent (in)     :: newRow
            this%rowIndx = newRow        
      end subroutine setRowTriplet

      elemental subroutine setColumnTriplet (this, newColumn) ! Accessor-method (SETter)
         class (Triplet), intent (in out) :: this
         integer (i4b),   intent (in)     :: newColumn
            this%colIndx = newColumn
      end subroutine setColumnTriplet 

      elemental subroutine setValuesTriplet (this, newValues) ! Accessor-method (SETter)
         class (Triplet), intent (in out) :: this
         real (wp),       intent (in)     :: newValues         
            this%values = newValues    
      end subroutine setValuesTriplet 

      elemental function IsDiagonalTriplet (this) result (return_val)
         class (Triplet), intent (in) :: this
         logical :: return_val
            return_val = .false.       
            if (this%rowIndx == this%colIndx) &
                    return_val = .true.
      end function IsDiagonalTriplet 

! ============
! ============
      function count_coincidences ( lst1, lst2 ) result ( num_coincidences )
         implicit none
         type ( Triplet ), intent ( in ) :: lst1( : ), lst2( : )
         integer  ( i4b ) :: num_coincidences
         ! === local variables
         integer (i4b) :: i, m
         
         num_coincidences = 0 
         if ( size ( lst1 ) >= size ( lst2 ) ) then
            m = size ( lst2 )     
            do i = 1, m
               if ( any ( lst1( : )%rowIndx == lst2( i )%rowIndx .AND. &
                          lst1( : )%colIndx == lst2( i )%colIndx ) )   &
                          num_coincidences  =  num_coincidences + 1
            end do 
         else
            m = size ( lst1 )
            do i = 1, m
               if ( any ( lst2( : )%rowIndx == lst1( i )%rowIndx .AND. &
                          lst2( : )%colIndx == lst1( i )%colIndx ) )   &
                          num_coincidences  =  num_coincidences + 1
            end do 
         end if
      end function count_coincidences

      subroutine getIndex_Of_Coincidences ( lst1, lst2,           &
                                            num_coincidences,     &
                                            lst1_positions,       &
                                            lst2_positions )
         implicit none
         type ( Triplet ), intent ( in ) :: lst1( : ), lst2( : )
         integer ( i4b ),  intent ( in ) :: num_coincidences  
         integer ( i4b ),  intent ( in out ) :: &
                 lst1_positions ( num_coincidences )
         integer ( i4b ),  intent ( in out ) :: &
                 lst2_positions ( num_coincidences )
         ! === local variables 
         integer ( i4b ) :: vecIndx1( size ( lst1 ) )
         integer ( i4b ) :: vecIndx2( size ( lst2 ) )
         integer ( i4b ) :: i, l, m, n

         m = size ( lst1 )
         n = size ( lst2 )
         ! === save the indexes of "lst1" and "lst2"
         forall ( i = 1:m ) vecIndx1( i ) = i
         forall ( i = 1:n ) vecIndx2( i ) = i

         if ( m >= n ) then ! === Open if block
            l = 1
            do i = 1, n
               if ( any( lst1( : )%rowIndx == lst2( i )%rowIndx .AND. &
                         lst1( : )%colIndx == lst2( i )%colIndx ) ) then
                 lst2_positions( l )   = vecIndx2( i )
                 lst1_positions( l:l ) = pack( vecIndx1,              &
                         lst1( : )%rowIndx == lst2( i )%rowIndx .AND. &
                         lst1( : )%colIndx == lst2( i )%colIndx ) 
                l = l + 1
               end if
            end do 
         else    ! === condition ( m < n )
            l = 1
            do i = 1, m
               if ( any( lst2( : )%rowIndx == lst1( i )%rowIndx .AND. &
                         lst2( : )%colIndx == lst1( i )%colIndx ) ) then
                 lst1_positions( l )   = vecIndx1( i )
                 lst2_positions( l:l ) = pack( vecIndx2,              &
                         lst2( : )%rowIndx == lst1( i )%rowIndx .AND. &
                         lst2( : )%colIndx == lst1( i )%colIndx ) 
                l = l + 1
               end if
            end do 
         end if ! === Close if block
      end subroutine getIndex_Of_Coincidences 


      subroutine lisTriplet_plus_lisTriplet (lst1, lst2)
         implicit none
         type ( Triplet ), allocatable, intent ( in out ) :: lst1( : )
         type ( Triplet ), allocatable, intent ( in )     :: lst2( : )
         ! === local variables 
         type ( Triplet ), allocatable :: tmp( : )
         integer ( i4b ),  allocatable :: jndx( : ), indx( : ) 
         integer ( i4b ) :: i, j, k, l, mm, len_lst1, len_lst2, ERR

         if ( .NOT. allocated( lst1 ) ) then ! if "lst1" is empty
            allocate ( lst1( size( lst2 ) ), STAT=ERR )
            if ( ERR == 0 ) then
               lst1 = lst2
            else
               stop ' allocation fail '
            end if
         else ! if "lst1" is already allocated
            !write (*, *) ' lst1 is allocated'
            len_lst1 = size ( lst1 )
            len_lst2 = size ( lst2 )
            ! ===
            k  = count_coincidences ( lst1, lst2)
            mm = len_lst1 + len_lst2 - k
            allocate ( jndx( k ), indx( k ) )
            call getIndex_Of_Coincidences ( lst1, lst2, k, jndx, indx )
            ! ===
            if ( len_lst2 == len_lst1 .AND. k == len_lst1 ) then ! trp1 = trp2
               ! ===     
               lst1( : )%values = lst1( : )%values + lst2( : )%values
               ! ===
            else if ( k > 0 ) then ! trp1_k = trp2_k, some elements are equal 
               ! ===     
               if ( mm-len_lst1 > 0 ) then     
                  allocate( tmp(mm), &
                      source=[lst1, ( triplet(0, 0, 0.0), i = 1, mm-len_lst1 ) ] )
               else 
                  allocate( tmp(mm), source = lst1 )
               end if
               ! === accumulate coincidences
               do j = 1, k
                  tmp( jndx( j ) )%values = tmp( jndx( j ) )%values + &
                                           lst2( indx( j ) )%values
               end do
               ! === add the remaining elements
               l = 1
               if ( len_lst2 > k ) then
                  do j = 1, len_lst2 
                     if ( all( j /= indx ) ) then
                        tmp( len_lst1 + l ) = lst2( j )     
                        l = l + 1
                     end if
                  end do
               end if 
               call move_alloc ( tmp, lst1 )
               ! ===
            else if ( k == 0 ) then  ! trp1 /= trp2, all the elements are different
               ! ===     
               allocate( tmp( mm ), source=[ lst1, lst2 ] )
               call move_alloc ( tmp, lst1 )
               ! ===
            end if ! === Close principal if- block
         ! ===
         end if ! Verify "lst1" allocation
      end subroutine lisTriplet_plus_lisTriplet 

      subroutine vec_To_lisTriplet ( lst1, elem_byRow , vec )
         implicit none
         type ( Triplet ), allocatable, intent ( out ) :: lst1( : )
         real ( wp ),                   intent ( in )  :: vec ( : )
         integer (i4b ), dimension (size( vec ) ), &
                                        intent ( out ) :: elem_byRow
         ! === lacal variables
         integer ( i4b ), allocatable :: enum_vec( : )
         integer ( i4b ), allocatable :: pos_TrueElements( : )
         real    ( wp  ), allocatable :: pos_nonZeroValues( : )
         logical                      :: TF_vec( size ( vec ) )
         integer ( i4b )              :: i, dim_vec, nonZeros, dim_lst1

            dim_vec = size ( vec )
            allocate ( enum_vec ( dim_vec ) )
            forall ( i = 1:dim_vec ) enum_vec ( i ) = i

            TF_vec   = vec /= 0.0_wp        
            nonZeros = count ( TF_vec )
            allocate ( pos_TrueElements ( nonZeros ), &
                       pos_nonZeroValues( nonZeros ) )
            pos_TrueElements  = pack( enum_vec, TF_vec )
            pos_nonZeroValues = pack( vec,      TF_vec )

            elem_byRow = 0
            where ( TF_vec ) elem_byRow = nonZeros

            dim_lst1 = nonZeros * nonZeros
            allocate ( lst1 ( dim_lst1 ) )
            lst1( : )%rowIndx = &
            reshape ( spread ( pos_TrueElements, 1, nonZeros ), [dim_lst1] )
            lst1( : )%colIndx = &
            reshape ( spread ( pos_TrueElements, 2, nonZeros ), [dim_lst1] )
            lst1( : )%values  = &
            vec_KroneckerProd_vec ( pos_nonZeroValues, pos_nonZeroValues )

      end subroutine vec_To_lisTriplet     

      function vec_KroneckerProd_vec ( vec1, vec2 ) result ( vec12 )
         implicit none
         real ( wp ),  intent ( in ) :: vec1 ( : ), vec2 ( : )
         real ( wp ) :: vec12 ( size ( vec1) * size ( vec2 ) )
         ! === local variables
         integer ( i4b ) :: i, dim_vec1, dim_vec2, indx

            dim_vec1 = size ( vec1 )
            dim_vec2 = size ( vec2 )

            indx = 0
            do i = 1, dim_vec1
               vec12 ( indx + 1 : i * dim_vec2) = &
                       vec1 ( i ) * vec2 ( : )
               indx = indx + dim_vec2
            end do
      end function vec_KroneckerProd_vec

      subroutine sparseVector_plus_sparseVector ( spV1, spV2, spV12 )
         implicit none
         type ( sparseVector ), intent ( in  ) :: spV1, spV2
         type ( sparseVector ), intent ( out ) :: spV12
         ! === local cariables 
         type ( sparseVector ) :: tmp
         integer ( i4b ) :: len_spV1, len_spV2, len_tmp
         integer ( i4b ) ::  i1, i2, j, m

         len_spV1 = size ( spV1%column )
         len_spV2 = size ( spV2%column )
         len_tmp  = len_spV1 + len_spV2

         i1 = 1
         i2 = 1
         j  = 1
         
         allocate ( tmp%column( len_tmp ) )
         allocate ( tmp%values( len_tmp ) )

         tmp%column( : ) = 0
         tmp%values( : ) = 0.0_wp

         do while ( ( len_spV1 - i1 ) >= 0 .AND.     &
                    ( len_spV2 - i2 ) >= 0 )
         !do while ( max( len_spV1 - i1, len_spV2 - i2 ) >= 0 )
            if ( spV1%column( i1 ) == spV2%column( i2 ) )     then
               tmp%column( j ) = spV1%column( i1 )
               tmp%values( j ) = spV1%values( i1 ) + &
                                 spV2%values( i2 )
                  i1 = i1 + 1
                  i2 = i2 + 1
                  j  = j  + 1
            else if ( spV1%column( i1 ) < spV2%column( i2 ) ) then
               tmp%column( j ) = spV1%column( i1 )
               tmp%values( j ) = spV1%values( i1 )
                  i1 = i1 + 1
                  j  = j  + 1
            else if ( spV1%column( i1 ) > spV2%column( i2 ) ) then
               tmp%column( j ) = spV2%column( i2 )
               tmp%values( j ) = spV2%values( i2 )
                  i2 = i2 + 1
                  j  = j  + 1
            end if
         end do 

         if ( ( len_spV1 - i1 ) <  0         .AND. &
              ( len_spV2 - i2 ) >= 0  )       then
            m = len_spV2 - i2
            tmp%column( j : j + m ) = spV2%column( i2 : )
            tmp%values( j : j + m ) = spV2%values( i2 : )
            spV12%column = tmp%column( 1 : j + m )
            spV12%values = tmp%values( 1 : j + m )
         else if ( ( len_spV2 - i2 ) <  0    .AND. &
                   ( len_spV1 - i1 ) >= 0 )   then
            m = len_spV1 - i1       
            tmp%column( j : j + m ) = spV1%column( i1 : )
            tmp%values( j : j + m ) = spV1%values( i1 : )
            spV12%column = tmp%column( 1 : j + m )
            spV12%values = tmp%values( 1 : j + m )
         else 
         spV12%column = tmp%column( 1 : j - 1 )
         spV12%values = tmp%values( 1 : j - 1 )
         end if

      end subroutine sparseVector_plus_sparseVector 

      function sparseMat_plus_sparseMat ( spM1, spM2 ) result ( spM12 )
         implicit none 
         type ( sparseMatrix ), intent ( in  ) :: spM1, spM2
         type ( sparseMatrix )                 :: spM12
         ! === local variables
         type ( sparseVector ) :: spV1, spV2, spV12
         type ( sparseMatrix ) :: tmpM
         integer ( i4b ) :: i, j, p1, p2
         integer ( i4b ) len_colM1, len_colM2, len_spV12
         
         p1 = 1
         p2 = 1
         j  = 1 

         if (.NOT.allocated( spM1%sparseVector%column ) ) then
            spM12 = spM2
            return
         end if

         len_colM1 = size( spM1%sparseVector%column )
         len_colM2 = size( spM2%sparseVector%column )

         ! allocate tmpM with the dimension of spM1 + spM2
         allocate ( tmpM%row( size( spM1%row ) ),              &
            tmpM%sparseVector%column( len_colM1 + len_colM2 ), &
            tmpM%sparseVector%values( len_colM1 + len_colM2 )  )

         do i = 1, size( spM1%row )
            if ( spM1%row( i ) > 0 .AND. spM2%row( i ) > 0 ) then
               spV1%column = &
                  spM1%sparseVector%column( p1 : p1 + spM1%row( i ) - 1 )
               spV1%values = &
                  spM1%sparseVector%values( p1 : p1 + spM1%row( i ) - 1 )
               ! ===
               spV2%column = &
                  spM2%sparseVector%column( p2 : p2 + spM2%row( i ) - 1 )
               spV2%values = &
                  spM2%sparseVector%values( p2 : p2 + spM2%row( i ) - 1 )
               ! === 
               call sparseVector_plus_sparseVector ( spV1, spV2, spV12 )
               len_spV12 = size( spV12%column )
               tmpM%row( i ) = len_spV12
               tmpM%sparseVector%column( j : j + len_spV12 - 1 ) = spV12%column
               tmpM%sparseVector%values( j : j + len_spV12 - 1 ) = spV12%values
               ! ===
               p1 = p1 + spM1%Row( i ) 
               p2 = p2 + spM2%Row( i )
               j  = j  + len_spV12 
               ! ===
               !deallocate ( spV1%column, spV2%column, spV12%column )
               !deallocate ( spV1%values, spV2%values, spV12%values )
               ! ===
            else if ( spM1%row( i ) > 0 .AND. spM2%row( i ) == 0 ) then 
               tmpM%sparseVector%column( j  : j  + spM1%row( i ) - 1 ) =     &
               spM1%sparseVector%column( p1 : p1 + spM1%row( i ) - 1 )
               tmpM%sparseVector%values( j  : j  + spM1%row( i ) - 1 ) =     &    
               spM1%sparseVector%values( p1 : p1 + spM1%row( i ) - 1 )
               tmpM%row( i ) = spM1%row ( i )
               ! ===
               p1 = p1 + spM1%Row( i ) 
               j  = j  + spM1%Row( i )
               ! ===
            else if ( spM1%row( i ) == 0 .AND. spM2%row( i ) > 0 ) then 
               tmpM%sparseVector%column( j  : j  + spM2%row( i ) - 1 ) =     &
               spM2%sparseVector%column( p2 : p2 + spM2%row( i ) - 1 )
               tmpM%sparseVector%values( j  : j  + spM2%row( i ) - 1 ) =     &    
               spM2%sparseVector%values( p2 : p2 + spM2%row( i ) - 1 )
               tmpM%row( i ) = spM2%row ( i )
               ! ===
               p2 = p2 + spM2%Row( i ) 
               j  = j  + spM2%Row( i ) 
               ! ===
            end if
         end do
         ! ===
         spM12%sparseVector%column = tmpM%sparseVector%column( 1 : j - 1 )
         spM12%sparseVector%values = tmpM%sparseVector%values( 1 : j - 1 )
         spM12%row = tmpM%row
         ! ===
      end function sparseMat_plus_sparseMat

      function getTrace_spM ( this ) result ( tr )
         implicit none
         type ( sparseMatrix ), intent ( in ) :: this
         real ( wp ) :: tr
         ! === local variables 
         integer ( i4b ) :: j, k, r

         tr = 0.0_wp
         j  = 1

         outer: do k = 1, size( this%row )
            if ( this%row( k ) == 0 ) cycle outer
            inner: do r = j, j + this%row( k ) - 1
               if ( this%sparseVector%column( r ) == k )  then
                  tr = tr + this%sparseVector%values( r )    
                  exit inner
               end if
            end do inner 
            j = j + this%row( k )
         end do outer

      end function getTrace_spM

      function getPurity_spM ( this ) result ( Purity )
         implicit none
         type ( sparseMatrix ), intent ( in ) :: this
         real ( wp ) :: Purity
         ! === local variables 
         real ( wp ), allocatable :: tmp( : )
         
         tmp = this%sparseVector%values( : )
         Purity = dot_product( tmp, tmp )
      end function getPurity_spM

      function getCoherence_spM ( this ) result ( Purity )
         implicit none
         type ( sparseMatrix ), intent ( in ) :: this
         real ( wp ) :: Purity
         ! === local variables 
         real ( wp ), allocatable :: tmp( : )
        
         tmp = this%sparseVector%values( : )
         tmp = abs( tmp )
         Purity = sum( tmp ) - 1.0_wp
      end function getCoherence_spM

      function getTrace_Trp ( lst ) result ( tr )
         implicit none
         type ( Triplet ), intent ( in ) :: lst( : )
         real ( wp ) :: tr
         ! === local variables
         integer ( i4b ) :: i
         real ( wp )     :: tmp ( size ( lst ) )
         tmp = lst( : )%values
         !tr = 0.0_wp
         !do i = 1, size ( lst )
         !   if ( lst(i)%rowIndx == lst(i)%colIndx ) &
         !           tr = tr + lst(i)%values
         !end do
         tr = 0.0_wp
         where ( lst(:)%rowIndx /= lst(:)%colIndx )
                 tmp = 0.0
         end where
         tr = tr + sum( pack( tmp, tmp /= 0.0 ) )
      end function getTrace_Trp

      function getPurity_Trp ( lst ) result ( tr2 )
         implicit none 
         type ( Triplet ), intent ( in ) :: lst( : )
         real ( wp ) :: tr2
         ! === local variables 
         real ( wp ) :: diagonal ( size ( lst ) )
         real ( wp ) :: off_diagonal ( size ( lst ) )
         real ( wp ) :: sumDiag, sumOffDiag

         diagonal = lst(:)%values
         where ( lst(:)%rowIndx /= lst(:)%colIndx ) &
                 diagonal = 0.0_wp
         sumDiag = sum ( pack( diagonal, diagonal /= 0.0_wp) ** 2 )        
         off_diagonal = lst(:)%values

         where ( lst(:)%rowIndx <= lst(:)%colIndx ) &
                 off_diagonal = 0.0_wp
         sumOffDiag = 2 * sum ( pack ( off_diagonal, &
                      off_diagonal /= 0.0_wp) ** 2 )
         tr2 = 0.0_wp
         tr2 = tr2 + sumDiag + sumOffDiag
      end function getPurity_Trp

      function l1_norm_Trp ( lst ) result ( cohe )
         implicit none
         type ( Triplet ), intent ( in ) :: lst( : )
         real ( wp ) :: cohe
         ! === local variables 
         real ( wp ) :: tmp( size ( lst ) )

         tmp = lst( : )%values
         where ( lst( : )%rowIndx == lst( : )%colIndx ) &
                         tmp = 0.0_wp
         cohe = 0.0_wp
         cohe = cohe + sum( abs( pack( tmp, tmp /= 0.0_wp ) ) )
      end function l1_norm_Trp

      function domains_Trp ( lst, domains ) result ( num_dom )
         implicit none
         type ( Triplet ), intent ( in ) :: lst( : )
         real ( wp ),      intent ( in ) :: domains( : )
         real ( wp ) :: num_dom 
         ! === local variables 
         integer ( i4b ) :: i, dim_lst

         dim_lst = size ( lst )
         num_dom = 0.0_wp
         do i = 1, dim_lst
            if ( lst(i)%rowIndx == lst(i)%colIndx ) then
               num_dom = num_dom + lst(i)%values *   &
                         domains( lst(i)%rowIndx )
            end if 
         end do
      end function domains_Trp



end module Class_Sparse
