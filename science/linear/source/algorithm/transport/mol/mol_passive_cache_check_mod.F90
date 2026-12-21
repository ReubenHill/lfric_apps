!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief EXPERIMENTAL: exhaustive checks of the tangent linear and adjoint
!>        MoL passive caches.
!> @details With the passive_cache_check_all namelist switch, every cache
!>          reuse is compared with a fresh recomputation, over the owned dofs
!>          and over each halo depth that is clean in the cached field.
!>          Differences are counted rather than fatal. Log messages usually
!>          come from rank zero only, so counts are reduced across ranks at
!>          the end of MoL calls, which every rank reaches together.
module mol_passive_cache_check_mod

  use constants_mod, only: i_def, r_def
  use field_mod,     only: field_type, field_proxy_type
  use lfric_mpi_mod, only: global_mpi
  use log_mod,       only: log_event, log_scratch_space, &
                           LOG_LEVEL_ERROR, LOG_LEVEL_INFO, LOG_LEVEL_WARNING

  implicit none

  private

  !> Number of MoL calls between cross-rank reductions
  integer(kind=i_def), parameter :: reduce_interval = 8_i_def
  !> Number of reductions between summaries when no new difference is found
  integer(kind=i_def), parameter :: summary_interval = 64_i_def
  !> Number of differences reported in detail on each rank
  integer(kind=i_def), parameter :: max_details = 10_i_def

  !> Check counts held as reals so that cross-rank sums cannot overflow
  type, public :: passive_cache_stats_type
    real(kind=r_def)    :: n_checks       = 0.0_r_def
    real(kind=r_def)    :: n_owned_diff   = 0.0_r_def
    real(kind=r_def)    :: n_halo_diff    = 0.0_r_def
    real(kind=r_def)    :: max_owned_diff = 0.0_r_def
    real(kind=r_def)    :: max_halo_diff  = 0.0_r_def
    real(kind=r_def)    :: reported_diff  = 0.0_r_def
    integer(kind=i_def) :: n_details      = 0_i_def
    integer(kind=i_def) :: n_calls        = 0_i_def
    integer(kind=i_def) :: n_reductions   = 0_i_def
  end type passive_cache_stats_type

  public :: passive_cache_compare
  public :: passive_cache_check_report

contains

  !> @brief Compare a cached field with a fresh recomputation and record any
  !>        difference in the owned dofs or the clean halo.
  !> @details The fresh field is copied, with any halo depths it already has
  !>          clean, and the copy is halo exchanged to the clean depth of the
  !>          cached field, as a kernel invoke would. The fresh field itself
  !>          is not changed. Every rank must call this together.
  !> @param[in,out] stats   Check statistics to update
  !> @param[in]     prefix  Cache and entry name (for reporting)
  !> @param[in]     name    Name of the checked quantity (for reporting)
  !> @param[in]     cached  Field held in the cache
  !> @param[in]     fresh   Freshly computed equivalent field
  subroutine passive_cache_compare( stats, prefix, name, cached, fresh )
    implicit none
    type(passive_cache_stats_type), intent(inout) :: stats
    character(len=*),               intent(in)    :: prefix
    character(len=*),               intent(in)    :: name
    type(field_type),               intent(in)    :: cached
    type(field_type),               intent(in)    :: fresh

    type(field_type)       :: halo_copy
    type(field_proxy_type) :: cached_proxy, fresh_proxy, copy_proxy
    integer(kind=i_def)    :: last_owned, first_dof, last_dof
    integer(kind=i_def)    :: clean_depth, copy_depth, depth, diff_depth
    integer(kind=i_def)    :: n_owned, n_halo, n_depth
    real(kind=r_def)       :: owned_diff, halo_diff

    cached_proxy = cached%get_proxy()
    fresh_proxy  = fresh%get_proxy()
    last_owned = cached_proxy%vspace%get_last_dof_owned()

    if ( last_owned /= fresh_proxy%vspace%get_last_dof_owned() ) then
      write( log_scratch_space, '(A)' ) trim(prefix) // ' ' // name //     &
          ' function spaces differ'
      call log_event( log_scratch_space, LOG_LEVEL_ERROR )
    end if

    n_owned    = 0_i_def
    owned_diff = 0.0_r_def
    if ( last_owned > 0 ) then
      n_owned = count( cached_proxy%data(1:last_owned) /=                   &
                       fresh_proxy%data(1:last_owned) )
      owned_diff = maxval( abs( cached_proxy%data(1:last_owned) -           &
                                fresh_proxy%data(1:last_owned) ) )
    end if

    n_halo     = 0_i_def
    halo_diff  = 0.0_r_def
    diff_depth = 0_i_def
    clean_depth = cached_proxy%get_clean_depth()
    if ( clean_depth > 0 ) then
      call halo_copy%initialise( cached%get_function_space(),               &
                                 halo_depth=cached_proxy%get_field_proxy_halo_depth() )
      copy_proxy = halo_copy%get_proxy()

      copy_depth = min( fresh_proxy%get_clean_depth(), clean_depth,         &
                        fresh_proxy%get_field_proxy_halo_depth() )
      if ( copy_depth > 0 ) then
        last_dof = fresh_proxy%vspace%get_last_dof_halo( copy_depth )
      else
        last_dof = last_owned
      end if
      if ( last_dof > 0 ) then
        copy_proxy%data(1:last_dof) = fresh_proxy%data(1:last_dof)
      end if
      call copy_proxy%set_dirty()
      if ( copy_depth > 0 ) call copy_proxy%set_clean( copy_depth )
      if ( copy_proxy%is_dirty( depth=clean_depth ) ) then
        call copy_proxy%halo_exchange( depth=clean_depth )
      end if

      first_dof = last_owned + 1_i_def
      do depth = 1, clean_depth
        last_dof = cached_proxy%vspace%get_last_dof_halo( depth )
        if ( last_dof >= first_dof ) then
          n_depth = count( cached_proxy%data(first_dof:last_dof) /=         &
                           copy_proxy%data(first_dof:last_dof) )
          if ( n_depth > 0 ) then
            if ( diff_depth == 0 ) diff_depth = depth
            n_halo = n_halo + n_depth
            halo_diff = max( halo_diff,                                     &
                             maxval( abs( cached_proxy%data(first_dof:last_dof) - &
                                          copy_proxy%data(first_dof:last_dof) ) ) )
          end if
        end if
        first_dof = last_dof + 1_i_def
      end do
    end if

    stats%n_checks = stats%n_checks + 1.0_r_def
    if ( n_owned > 0 ) then
      stats%n_owned_diff   = stats%n_owned_diff + 1.0_r_def
      stats%max_owned_diff = max( stats%max_owned_diff, owned_diff )
    end if
    if ( n_halo > 0 ) then
      stats%n_halo_diff   = stats%n_halo_diff + 1.0_r_def
      stats%max_halo_diff = max( stats%max_halo_diff, halo_diff )
    end if

    if ( ( n_owned > 0 .or. n_halo > 0 ) .and. stats%n_details < max_details ) then
      stats%n_details = stats%n_details + 1_i_def
      write( log_scratch_space, '(A,I0,A,ES12.4,A,I0,A,ES12.4,A,I0,A,I0)' ) &
          trim(prefix) // ' ' // name // ' differs from recomputation:' //  &
          ' owned dofs ', n_owned, ' (max abs diff ', owned_diff,           &
          '), halo dofs ', n_halo, ' (max abs diff ', halo_diff,            &
          '), first halo depth ', diff_depth, ' of clean depth ', clean_depth
      call log_event( log_scratch_space, LOG_LEVEL_WARNING )
    end if

  end subroutine passive_cache_compare

  !> @brief Count one MoL call and periodically report the check statistics
  !>        summed over all ranks.
  !> @details Logs whenever the cross-rank count of differences grows, and
  !>          otherwise every summary_interval reductions. Every rank must
  !>          call this together.
  !> @param[in,out] stats   Check statistics
  !> @param[in]     prefix  Cache name (for reporting)
  subroutine passive_cache_check_report( stats, prefix )
    implicit none
    type(passive_cache_stats_type), intent(inout) :: stats
    character(len=*),               intent(in)    :: prefix

    real(kind=r_def) :: g_checks, g_owned, g_halo, g_max_owned, g_max_halo

    stats%n_calls = stats%n_calls + 1_i_def
    if ( mod( stats%n_calls, reduce_interval ) /= 0 ) return
    stats%n_reductions = stats%n_reductions + 1_i_def

    call global_mpi%global_sum( stats%n_checks, g_checks )
    call global_mpi%global_sum( stats%n_owned_diff, g_owned )
    call global_mpi%global_sum( stats%n_halo_diff, g_halo )
    call global_mpi%global_max( stats%max_owned_diff, g_max_owned )
    call global_mpi%global_max( stats%max_halo_diff, g_max_halo )

    if ( g_owned + g_halo > stats%reported_diff .or.                       &
         stats%n_reductions == 1_i_def .or.                                &
         mod( stats%n_reductions, summary_interval ) == 0 ) then
      stats%reported_diff = g_owned + g_halo
      write( log_scratch_space, '(A,I0,A,ES12.5,A,ES12.5,A,ES12.4,A,ES12.5,A,ES12.4,A)' ) &
          trim(prefix) // ' exhaustive checks after ', stats%n_calls,       &
          ' MoL calls, all ranks: ', g_checks, ' checks, ', g_owned,        &
          ' with owned differences (max ', g_max_owned, '), ', g_halo,      &
          ' with halo differences (max ', g_max_halo, ')'
      if ( g_owned + g_halo > 0.0_r_def ) then
        call log_event( log_scratch_space, LOG_LEVEL_WARNING )
      else
        call log_event( log_scratch_space, LOG_LEVEL_INFO )
      end if
    end if

  end subroutine passive_cache_check_report

end module mol_passive_cache_check_mod
