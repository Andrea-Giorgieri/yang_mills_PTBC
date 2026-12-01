AC_PREREQ([2.59])
AC_INIT([yang_mills], [0.7.3], [claudio.bonati82@gmail.com])
AM_INIT_AUTOMAKE([foreign subdir-objects])
AC_CONFIG_SRCDIR([./include/macro.h])
AC_CONFIG_HEADERS([config.h])


# Overwrite default compiler flags if not set by the user
if test x${ac_cv_env_CFLAGS_set} != xset; then
  CFLAGS=''
fi
if test x${ac_cv_env_CPPFLAGS_set} != xset; then
  CPPFLAGS=''
fi


### GENERAL CHECKS

# Checks for programs.
AC_PROG_AWK
AC_PROG_CC

# Checks for header files.
AC_CHECK_HEADERS([complex.h], [], [AC_MSG_ERROR([Required header complex.h not found.])])

AC_CHECK_HEADERS([limits.h], [], [AC_MSG_ERROR([Required header limits.h not found.])])

AC_CHECK_HEADERS([math.h], [], [AC_MSG_ERROR([Required header math.h not found.])])

AC_CHECK_HEADERS([openssl/md5.h], [has_md5=yes],
     [AC_MSG_WARN([
   *****
   openssl/md5.h not found. It will not be possible to assign an hash to a configuration.
   *****
     ])])

AC_CHECK_HEADERS([stdio.h], [], [AC_MSG_ERROR([Required header stdio.h not found.])])

AC_CHECK_HEADERS([stdlib.h], [], [AC_MSG_ERROR([Required header stdlib.h not found.])])

AC_CHECK_HEADERS([time.h], [], [AC_MSG_ERROR([Required header time.h not found.])])

# Checks for libraries.
AC_SEARCH_LIBS([MD5_Init], [crypto], [has_crypto=yes],
     [AC_MSG_WARN([
   *****
   crypto library not found. It will not be possible to assign an hash to a configuration.
   *****
     ])])

AC_SEARCH_LIBS([sqrt], [m], [],
     [AC_MSG_FAILURE([Required c mathematical library not found.])])


# Checks for typedefs, structures, and compiler characteristics.
AC_C_INLINE
AC_TYPE_UINT32_T
AC_TYPE_UINT64_T


### ENABLE OPTIONS

AC_ARG_ENABLE([use-openmp],
              [AS_HELP_STRING([--enable-use-openmp],
                              [to enable the use of OpenMP])],
              [use_openmp=yes],
              [use_openmp=no])

AC_ARG_ENABLE([use-openacc],
              [AS_HELP_STRING([--enable-use-openacc],
                              [to enable GPU offloading with OpenACC (incompatible with --enable-use-openmp)])],
              [use_openacc=${enableval}],
              [use_openacc=no])

AC_ARG_ENABLE([use-theta],
              [AS_HELP_STRING([--enable-use-theta],
                              [to enable the use of an imaginary theta term])],
              [use_theta=yes],
              [use_theta=no])

AC_ARG_ENABLE([use-multicanonical],
              [AS_HELP_STRING([--enable-use-multicanonical],
                              [to enable the use of the multicanonical algorithm])],
              [use_multicanonical=yes],
              [use_multicanonical=no])

AC_ARG_ENABLE([rng-philox],
              [AS_HELP_STRING([--enable-rng-philox],
                              [to use the counter-based Philox4x32-10 random number generator with one stream per lattice site
                               instead of dSFMT with one stream per thread (always enabled with --enable-use-openacc)])],
              [rng_philox=${enableval}],
              [rng_philox=no])

AC_ARG_ENABLE([meas-replica],
              [AS_HELP_STRING([--enable-meas-replica],
                              [to enable the measurement of observables on parallel tempering replicas])],
              [meas_replica=yes],
              [meas_replica=no])

AC_ARG_ENABLE([debug],
              [AS_HELP_STRING([--enable-debug],
                              [to enable debug mode])],
              [debug=yes],
              [debug=no])



### FURTHER CHECKS

# check whether the compiler is NVIDIA HPC SDK (nvc), which needs different warning flags
AC_MSG_CHECKING([whether the C compiler is NVIDIA nvc])
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[
#ifndef __NVCOMPILER
#error "not nvc"
#endif
]], [[]])],
  [is_nvc=yes],
  [is_nvc=no])
AC_MSG_RESULT([${is_nvc}])

# nvc (tested 26.1, -O2/-O3, without -acc) wrongly fuses the element loops of consecutive inlined
# restrict-qualified matrix functions acting on the same matrix (e.g. in clover()), giving wrong results.
# Loop fusion is disabled; the flag is appended to CFLAGS because it must follow -O2/-O3 to be effective.
if test x${is_nvc} = xyes; then
  CFLAGS="${CFLAGS} -Mvect=nofuse"
fi

if test x${use_openacc} = xyes; then
  if test x${use_openmp} = xyes; then
    AC_MSG_ERROR([--enable-use-openacc and --enable-use-openmp cannot be used together])
  fi

  # default OpenACC flags, if not set by the user
  if test "x${OPENACC_CFLAGS}" = x; then
    if test x${is_nvc} = xyes; then
      OPENACC_CFLAGS='-acc=gpu'
    else
      OPENACC_CFLAGS='-fopenacc'
    fi
  fi

  # nvc: no automatic parallelization of the loops without an acc loop directive. With NCOLOR >= 4 nvc otherwise
  # vectorizes the inner NCOLOR*NCOLOR loops of the inlined acc routine seq functions and leaves the site loops on gangs
  # only (one active thread per warp). The site loops have explicit "gang vector" clauses (inner loops then sequential
  # by the OpenACC rules); this is a second safeguard, added also to user flags unless they mention autopar.
  if test x${is_nvc} = xyes; then
    case "${OPENACC_CFLAGS}" in
      *autopar*) ;;
      *) OPENACC_CFLAGS="${OPENACC_CFLAGS} -acc=noautopar" ;;
    esac
  fi

  # check that the compiler accepts the OpenACC flags and provides openacc.h
  AC_MSG_CHECKING([whether ${CC} supports OpenACC with flags ${OPENACC_CFLAGS}])
  save_CFLAGS=${CFLAGS}
  CFLAGS="${CFLAGS} ${OPENACC_CFLAGS}"
  AC_LINK_IFELSE([AC_LANG_PROGRAM([[
#include <openacc.h>
#ifndef _OPENACC
#error "_OPENACC not defined"
#endif
]], [[return acc_get_num_devices(acc_device_nvidia) < 0;]])],
    [AC_MSG_RESULT([yes])],
    [AC_MSG_RESULT([no])
     AC_MSG_ERROR([the compiler ${CC} does not support OpenACC with flags ${OPENACC_CFLAGS}])])
  CFLAGS=${save_CFLAGS}
else
  OPENACC_CFLAGS=''
fi
AC_SUBST(OPENACC_CFLAGS)

if test x${use_openmp} = xyes; then
  # Intel oneAPI icx: -qopenmp (Intel OpenMP runtime, as icc). AC_OPENMP would pick -fopenmp, which icx accepts with
  # the warning -Wrecommended-option, an error under the -Werror of Makefile.am. A value given on the command line
  # (ac_cv_prog_c_openmp=...) is kept.
  case `${CC} --version 2>/dev/null | head -1` in
    *oneAPI*) : ${ac_cv_prog_c_openmp=-qopenmp} ;;
  esac
  #check for openmp options
  AC_OPENMP

  #check for headers
  AC_CHECK_HEADERS([omp.h], [], [AC_MSG_ERROR([Required header omp.h not found.])])
fi



### CONFIGURATION VARIABLES

AC_ARG_VAR(N_c, the number of colors (default 2))

AC_ARG_VAR(Num_levels, the number of levels in multilevel (default 1))

AC_ARG_VAR(Num_threads, number of threads to be used in OpenMP (default 1))

AC_ARG_VAR(Num_devices, maximum number of GPUs per node that can be used with OpenACC (default 4))

AC_ARG_VAR(ST_dim, spacetime dimensionality (default 4))

AC_ARG_VAR(Link_block, sites per block of the AoSoA storage of the gauge links: a power of 2 from 1 to 256 (default 32; 1 = one site per block = AoS))

AC_ARG_VAR(OPENACC_CFLAGS, flags to enable OpenACC (default -acc=gpu for nvc, -fopenacc otherwise; nvc: -acc=noautopar appended))



### DEFINITIONS

if test x${has_md5}x${has_crypto} = xyesxyes; then
  AC_DEFINE(HASH_MODE,, [Activate the computation of the hash function of the configuration])
fi

if test x${use_openmp} = xyes; then
  AC_DEFINE(OPENMP_MODE,, [Enable the use of OpenMP])
fi

if test x${use_openacc} = xyes; then
  AC_DEFINE(OPENACC_MODE,, [Enable GPU offloading with OpenACC])
  # random numbers on GPU need one small generator state per lattice site
  rng_philox=yes
fi

if test x${rng_philox} = xyes; then
  AC_DEFINE(RNG_PHILOX_MODE,, [Use the Philox4x32-10 random number generator with one stream per lattice site])
fi

if test x${use_theta} = xyes; then
  AC_DEFINE(THETA_MODE,, [Enable the use of an imaginary theta term])
fi

if test x${use_multicanonical} = xyes; then
  AC_DEFINE(MULTICANONICAL_MODE,, [Enable the use of the multicanonical algorithm])
fi

if test x${meas_replica} = xyes; then
  AC_DEFINE(REPLICA_MEAS_MODE,, [Enable measurement of observables on parallel tempering replicas])
fi

if test x${debug} = xyes; then
  AC_DEFINE(DEBUG,, [Enable debug mode])
fi



### TEST
if test x${N_c} = x; then
  AC_MSG_WARN([
   *****
   No chosen value for N_c: using the default N_c=2
   *****
   ])
  AC_DEFINE_UNQUOTED(NCOLOR, 2, [Number of colors])
else
  AC_DEFINE_UNQUOTED(NCOLOR, ${N_c}, [Number of colors])
fi

if test x${Num_levels} = x; then
  AC_MSG_WARN([
   *****
   No chosen value for Num_levels: using the default Num_levels=1
   *****
   ])
  AC_DEFINE_UNQUOTED(NLEVELS, 1, [Number of levels])
else
  AC_DEFINE_UNQUOTED(NLEVELS, ${Num_levels}, [Number of levels])
fi

if test x${use_openmp} = xyes; then
  if test x${Num_threads} = x; then
    AC_MSG_WARN([
   *****
   No chosen value for Num_threads: using the default value 1
   *****
   ])
    AC_DEFINE_UNQUOTED(NTHREADS, 1, [Number of threads to be used in OpenMP])
  else
    AC_DEFINE_UNQUOTED(NTHREADS, ${Num_threads}, [Number of threads to be used in OpenMP])
  fi
else
  AC_DEFINE_UNQUOTED(NTHREADS, 1, [Number of threads to be used in OpenMP])
fi

# maximum number of devices (also used on CPU to simulate the splitting of the replicas among devices)
if test x${Num_devices} = x; then
  AC_DEFINE_UNQUOTED(MAX_DEVICES, 4, [Maximum number of GPUs per node])
else
  AC_DEFINE_UNQUOTED(MAX_DEVICES, ${Num_devices}, [Maximum number of GPUs per node])
fi

if test x${ST_dim} = x; then
  AC_MSG_WARN([
   *****
   No chosen value for ST_dim: using the default ST_dim=4
   *****
   ])
  AC_DEFINE_UNQUOTED(STDIM, 4, [Spacetime dimensionality])
else
  AC_DEFINE_UNQUOTED(STDIM, ${ST_dim}, [Spacetime dimensionality])
fi

# block size B of the AoSoA storage of the links (docs/link_layout.md): B consecutive sites of the even/odd ordering
# share a block, inside which the site index runs fastest. Powers of 2 only (index arithmetic with shifts and masks).
if test x${Link_block} = x; then
  Link_block=32
fi
case "${Link_block}" in
  1|2|4|8|16|32|64|128|256) ;;
  *) AC_MSG_ERROR([Link_block must be a power of 2 from 1 to 256 (got ${Link_block})]) ;;
esac
AC_DEFINE_UNQUOTED(LINK_BLOCK, ${Link_block}, [Sites per block of the AoSoA storage of the gauge links (1 = AoS)])


### CONDITIONALS

AM_CONDITIONAL([CRYPTO_COMPILATION], [test x${has_crypto}x${has_md5} = xyesxyes])

AM_CONDITIONAL([OPENACC_COMPILATION], [test x${use_openacc} = xyes])

AM_CONDITIONAL([NVC_COMPILATION], [test x${is_nvc} = xyes])



AC_CONFIG_FILES([Makefile])
AC_OUTPUT
