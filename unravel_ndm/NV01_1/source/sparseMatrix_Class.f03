module sparseMatrix_Class
   use my_prec, only: i4b, wp => sp
   implicit none

   private ! === Make Module-entities "private" by default.

   type, public :: sparseVector ! DT explicity declared "public".
          integer ( i4b ), allocatable :: column( : )
          real    (  wp ), allocatable :: values( : )
          contains
          private ! === Make "methods" private by default.
          procedure, public :: getLength => getLengthSparseVector
          procedure, public :: getColumn => getColumnSparseVector
          procedure, public :: getValues => getValuesSparseVector
          !procedure, public :: setLength => setLengthSparseVector
          !procedure, public :: setColumn => setColumnSparseVector
          !procedure, public :: setValues => setValuesSparseVector
   end type sparseVector 
 
   type, public, extends( sparseVector ) :: sparseMatrix ! DT explicity declared "public"
          integer ( i4b ), allocatable :: row( : )
          contains
          private ! === Make "methods" private by default.
          procedure, public :: getRow    => getRowSparseMatrix
   end type sparseMatrix

   public :: sp_Zero, sp_init !constant_SparseMatrix,  !zero_SparseMatrix
   public :: vec_To_sparseMatrix
   public :: sp_Plus
   public :: spCopy_A_To_B
   public :: getTrace_spM, getCoherence_spM, getPurity_spM

   interface operator (.plus.)
       module procedure sparseMat_plus_sparseMat
   end interface 

   interface sp_Zero
           module procedure zero_SparseMatrix
   end interface

   interface sp_null
           module procedure null_SparseVector
   end interface

   interface sp_init
           module procedure constant_SparseVector, &
                            constant_SparseMatrix
   end interface

   interface sp_Plus
           module procedure sparseVector_plus_sparseVector
           module procedure sparseMat_plus_sparseMat
   end interface


   contains


      ! ====================================================
      ! Constructor for sparse Matrix
      !
      function constant_SparseVector (col, val) result ( newVector )
         implicit none
         integer ( i4b ), intent ( in ) :: col ( : )
         real    ( wp  ), intent ( in ) :: val ( : )     
         type    ( sparseVector )       :: newVector
         
         if ( allocated( newVector%column ) ) &
             deallocate( newVector%column,    &
                         newVector%values   )    
         newVector%column = col
         newVector%values = val
      end function constant_SparseVector   

      ! ====================================================
      ! Constructor for zero sparse Vector
      !
      function null_SparseVector ( ) result ( zeroVector )
         implicit none
         type ( sparseVector ) :: zeroVector

         if ( allocated( zeroVector%column ) ) &
             deallocate( zeroVector%column,    &
                         zeroVector%values   )  

         zeroVector%column = [ 0 ]
         zeroVector%values = [ 0.0_wp ]
      end function null_SparseVector


      ! ====================================================
      ! Constructor for sparse Matrix
      !
      function constant_SparseMatrix ( row, col, val) result ( newMatrix )
         integer ( i4b ), intent ( in ) :: row( : ), col( : )
         real    ( wp  ), intent ( in ) :: val( : )
         type    ( sparseMatrix )       :: newMatrix
         ! === local variables 

         if (  allocated( newMatrix%row ) )              &
              deallocate( newMatrix%row,                 & 
                          newMatrix%sparseVector%column, & 
                          newMatrix%sparseVector%values  )

         newMatrix%row = row
         newMatrix%sparseVector%column = col
         newMatrix%sparseVector%values = val
      end function constant_SparseMatrix

      ! ====================================================
      ! Constructor for zero sparse Matrix
      ! 
      function zero_SparseMatrix ( ) result ( zeroMatrix )
         type ( sparseMatrix ) :: zeroMatrix
            
            if (  allocated( zeroMatrix%row ) )              &
                 deallocate( zeroMatrix%row,                 & 
                             zeroMatrix%sparseVector%column, & 
                             zeroMatrix%sparseVector%values  )
                      
               zeroMatrix%row = [ 0 ]                   
               zeroMatrix%sparseVector%column = [ 0 ]
               zeroMatrix%sparseVector%values = [ 0.0_wp ]
      end function zero_SparseMatrix

      ! ====================================================
      ! copy sparse Matrix "A" to sparse matrix "B"
      !
      subroutine spCopy_A_To_B ( A, B )
         implicit none
         type ( sparseMatrix ), intent ( in out ) :: A
         type ( sparseMatrix ), intent (    out ) :: B

         if ( allocated( B%row ) )                     &
             deallocate( B%row, B%sparseVector%column, &
                                B%sparseVector%values  )

         call move_alloc( A%row, B%row )
         call move_alloc( A%sparseVector%column, B%sparseVector%column)      
         call move_alloc( A%sparseVector%values, B%sparseVector%values)
      end subroutine spCopy_A_To_B      

      ! ====================================================
      ! Accessor-methods (GETter)
      ! ====================================================
      function getLengthSparseVector ( this ) result ( lenn )
         Class ( sparseVector ), intent ( in ) :: this
         integer ( i4b )                       :: lenn
            lenn = size ( this%column )
      end function getLengthSparseVector

      function getColumnSparseVector ( this ) result ( column ) 
         class   ( sparseVector ), intent (in) :: this
         integer (i4b), &
                 dimension(size(this%column))  :: column
            column = this%column
      end function getColumnSparseVector 

      function getValuesSparseVector ( this ) result ( values )
         class ( sparseVector ), intent ( in )    :: this
         real  ( wp ), &
                 dimension( size( this%values ) ) :: values        
            values = this%values     
      end function getValuesSparseVector

      ! === For sparse Matrix 
      function getRowSparseMatrix ( this ) result ( row )  
         class ( sparseMatrix ), intent ( in ) :: this 
         integer (i4b), &
                 dimension( size( this%Row ) ) :: row          
            row = this%row
      end function getRowSparseMatrix

      ! ====================================================
      ! Accessor-methods (GETter)
      ! ====================================================


! ============
! ============
      ! ===============================================================
      !                                             vec_To_sparseMatrix
      ! ---------------------------------------------------------------
      ! This function create a sparse matrix "spMat" from a ket vector
      ! called "vec". 
      ! NOTE: Let "Rho" be adensity matrix, spMat keep only Up-Trinagu-
      ! lar part of Rho.
      ! Example :
      !       | 0  0  0  0  |          Rho.row    = [ 0   2   0   1 ]^t
      ! Rho = ! 0 r22 0 r24 |  <=====  Rho.column = [ 2   4   4 ]^t
      !       ! 0  0  0  0  |          Rho.values = [r22 r24 r44]^t
      !       | 0 r42 0 r44 |
      ! ===============================================================
      subroutine vec_To_sparseMatrix ( spMat , vec )
         use my_prec, only: i4b, dp, wp => sp
         implicit none
         type ( sparseMatrix ),  intent ( out ) :: spMat
         real ( dp ),            intent ( in  ) :: vec ( : )
         ! ============================================ local variables
         ! ============================================================
         integer ( i4b ), allocatable :: enum_vec( : )
         integer ( i4b ), allocatable :: pos_TrueElements ( : )
         real    ( wp  ), allocatable :: pos_nonZeroValues( : )
         logical                      :: TF_vec( size ( vec ) )
         integer ( i4b )              :: i, dim_vec, nonZeros
         integer ( i4b )              :: j, k, m, dim_lst1

         ! ============================== Enumerate the elements of vec
         ! ============================================================
            dim_vec = size ( vec )
            allocate ( enum_vec ( dim_vec ) )
            forall ( i = 1:dim_vec ) enum_vec ( i ) = i

         ! ===================== save non-zero values and its positions
         ! ============================================================
            TF_vec   = vec /= 0.0_wp        
            nonZeros = count ( TF_vec )
            allocate ( pos_TrueElements ( nonZeros ),  &
                       pos_nonZeroValues( nonZeros )   )
            pos_TrueElements  = pack( enum_vec, TF_vec )
            pos_nonZeroValues = pack( vec,      TF_vec )

         ! =============================== Ensure spMat is free od data
         ! ============================================================
            if ( allocated ( spMat%row) )               &
                 deallocate( spMat%row,                 & 
                             spMat%sparseVector%column, & 
                             spMat%sparseVector%values  )

         ! =================== allocate spMat with apropiate dimensions           
         ! ============================================================
            if ( MOD( nonZeros, 2 ) == 0 ) then
               dim_lst1 = ( nonZeros + 1 ) * ( nonZeros / 2 )  
            else
               dim_lst1 = ( ( nonZeros + 1 ) / 2 ) * nonZeros  
            end if
            allocate ( spMat%row( dim_vec ),            &
            spMat%sparseVector%column( dim_lst1 ),      &
            spMat%sparseVector%values( dim_lst1 )       )

         ! ======================= pass row, column and values to spMat
         ! ============================================================
            spMat%row = 0
            m         = 1
            do j = 1, nonZeros
         ! ==================================== save # elements per row
         ! ============================================================
               spMat%row( pos_TrueElements( j ) ) = nonZeros - ( j - 1 )

               do k = j, nonZeros 
               ! ======================== save column indexes an values  
               ! ======================================================
                  spMat%sparseVector%column( m ) =                    &
                  pos_TrueElements( k )  
                  spMat%sparseVector%values( m ) =                    &
                  pos_nonZeroValues( j ) * pos_nonZeroValues( k ) 
                  m = m + 1
               end do 
            end do 
            
         ! ============================ save the element by row
         ! ====================================================
         !   spMat%row = 0
         !   where ( TF_vec ) spMat%row = nonZeros

         ! ====================== save column indexes an values  
         ! ====================================================
         !   dim_lst1 = nonZeros * nonZeros
         !   spMat%sparseVector%column = &
         !   reshape ( spread ( pos_TrueElements, 2, nonZeros ), [dim_lst1] )
         !   spMat%sparseVector%values = &
         !   vec_KroneckerProd_vec ( pos_nonZeroValues, pos_nonZeroValues )

      end subroutine vec_To_sparseMatrix     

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

      function sparseVector_plus_sparseVector ( spV1, spV2 ) &
                     result ( spV12 )
         implicit none
         type ( sparseVector ), intent ( in  ) :: spV1, spV2
         type ( sparseVector )                 :: spV12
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

      end function sparseVector_plus_sparseVector 

      function sparseMat_plus_sparseMat ( spM1, spM2 ) result ( spM12 )
         implicit none 
         type ( sparseMatrix ), intent ( in  ) :: spM1, spM2
         type ( sparseMatrix )                 :: spM12
         ! === local variables
         type ( sparseVector ) :: spV1, spV2, spV12
         type ( sparseMatrix ) :: tmpM
         integer ( i4b ) :: i, j, p1, p2, len_tmpM
         integer ( i4b ) len_colM1, len_colM2, len_spV12
         
         p1 = 1
         p2 = 1
         j  = 1 

         if (.NOT.allocated( spM1%row ) ) then
            spM12 = spM2
            return
         end if

         if ( size(spM1%row) == 1) then
            if (       all( spM1%row == [0] .AND.&
            spM1%sparseVector%column == [0] .AND.&
            spM1%sparseVector%values == [0.0_wp] ) ) then
               spM12 = spM2
               return
            end if
         end if

         if ( size( spM1%row ) /= size( spM2%row ) ) then
            stop ' Error in spM_plus_spM: # of rows non compatible...'
         end if

         len_tmpM  = size( spM2%row )
         len_colM1 = size( spM1%sparseVector%column )
         len_colM2 = size( spM2%sparseVector%column )

         ! allocate tmpM with the dimension of spM1 + spM2
         allocate ( tmpM%row( len_tmpM ),                      &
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
               spV12 = sparseVector_plus_sparseVector ( spV1, spV2 )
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
            else 
               tmpM%row( i ) = 0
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
         ! ============================ local variables 
         real ( wp ), allocatable :: tmp( : )
         real ( wp )              :: diagonal
         integer                  :: j, k, r
         
         diagonal = 0.0_wp
         j        = 1
         outer: do k = 1, size( this%row )
            if ( this%row( k ) == 0 ) cycle outer
            inner: do r = j, j + this%row( k ) - 1
               if ( this%sparseVector%column( r ) == k )  then
                  diagonal = diagonal +                      &
                           this%sparseVector%values( r ) ** 2    
                  exit inner
               end if
            end do inner 
            j = j + this%row( k )
         end do outer

         tmp = this%sparseVector%values( : )
         Purity = 2.0_wp * dot_product( tmp, tmp ) - diagonal

      end function getPurity_spM

      function getCoherence_spM ( this ) result ( Cohe )
         implicit none
         type ( sparseMatrix ), intent ( in ) :: this
         real ( wp ) :: Cohe
         ! === local variables 
         real ( wp ), allocatable :: tmp( : )
        
         tmp  = this%sparseVector%values( : )
         tmp  = abs( tmp )
         Cohe = 2.0_wp * max( 0.0_wp, (sum( tmp ) - 1.0_wp) )

      end function getCoherence_spM


end module sparseMatrix_Class
