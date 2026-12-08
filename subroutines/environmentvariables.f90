module envvars
    implicit none

contains

    ! Read an environment variable and allocate it.
    subroutine read_env_alloc(outstring, name, required)
        character(:), allocatable, intent(out) :: outstring
        character(len=*), intent(in) :: name
        logical, intent(in), optional :: required
        integer :: len, stat
        logical :: is_required

        ! Is this a required environment variable?
        is_required = .false.
        if (present(required)) is_required = required

        call get_environment_variable(name, length=len, status=stat)

        if (stat /= 0) then
            if (is_required) then
                print *, "reltrans error: required environment variable '" // trim(name) // "' is not set."
                stop
            end if

            ! Else allocate an empty array
            allocate(character(len=0) :: outstring)
            return
        end if


        ! Allocate the memory to return:
        allocate(character(len=len) :: outstring)

        call get_environment_variable(name, value=outstring, status=stat)

        if (stat /= 0) then
          print *, "reltrans error: could not read environment variable '" // trim(name) // "'."
          stop
        end if

    end subroutine


    ! Read an environment variable as an integer.
    function read_env_integer(name, default) result(val_int)
        character(len=*), intent(in) :: name
        integer, intent(in), optional :: default
        integer :: val_int
        integer :: stat
        character(:), allocatable :: val

        call read_env_alloc(val, name, .false.)

        if (len_trim(val) == 0) then
            if (present(default)) then
                val_int = default
                return
            end if

            print *, "reltrans error: required environment variable '" // trim(name) // "' is not set."
            stop
        end if

        read(val, *, iostat=stat) val_int
        if (stat /= 0) then
            print *, "reltrans error: environment variable '" // trim(name) // "' is not an integer."
            stop
        end if

        deallocate(val)
    end function read_env_integer

    ! Read an environment variable as a float.
    function read_env_real(name, default) result(val_real)
        use rtconstants, only: wp
        character(len=*), intent(in) :: name
        real(wp), intent(in), optional :: default
        real(wp) :: val_real
        integer :: stat
        character(:), allocatable :: val

        call read_env_alloc(val, name, .false.)

        if (len_trim(val) == 0) then
            if (present(default)) then
                val_real = default
                return
            end if

            print *, "reltrans error: required environment variable '" // trim(name) // "' is not set."
            stop
        end if

        read(val, *, iostat=stat) val_real
        if (stat /= 0) then
            print *, "reltrans error: environment variable '" // trim(name) // "' is not a float."
            stop
        end if

        deallocate(val)
    end function read_env_real

end module envvars
