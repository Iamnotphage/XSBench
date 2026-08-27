DEV_PRO_PATH:=/thfs3/software/programming_env/mt3000_programming_env
DEV_CC_ROOT_PATH:=${DEV_PRO_PATH}/dsp_compiler
HTHREADS_ROOT_PATH:=${DEV_PRO_PATH}/hthreads
HTHREADS_INCLUDE_PATH:=${HTHREADS_ROOT_PATH}/include
HTHREADS_LIB_PATH:=${HTHREADS_ROOT_PATH}/lib

EXECUTABLE:=xsbench

# Problem size, grid type and lookup count are run-time options, exactly as in
# the upstream backends. See ./xsbench -h, or the mt3000/README.md.

# --- Host (GP CPU) ---
HOS_CC:=gcc
HOS_SRC:=$(EXECUTABLE).hos.c io.c
HOS_LDFLAGS:=-L${HTHREADS_LIB_PATH} -lhthread_host -lm -lpthread
HOS_CFLAGS:=-Wall -O3 -I${HTHREADS_INCLUDE_PATH} -Wno-unused-variable -Wno-unused-function

# --- Device (DSP) ---
DEV_CC_BIN_PATH:=${DEV_CC_ROOT_PATH}/bin
DEV_CC:=${DEV_CC_BIN_PATH}/MT-3000-gcc
DEV_LD:=${DEV_CC_BIN_PATH}/MT-3000-ld
DEV_MAKEDAT:=${DEV_CC_BIN_PATH}/MT-3000-makedat
DEV_CC_INCLUDE_PATH:=${DEV_CC_ROOT_PATH}/include
DEV_CC_LIB_PATH:=${DEV_CC_ROOT_PATH}/lib

DEV_INCLUDE_PATH:=${DEV_CC_INCLUDE_PATH} ${HTHREADS_INCLUDE_PATH}
DEV_INCLUDE_FLAGS:=$(foreach i, ${DEV_INCLUDE_PATH}, -I${i})
DEV_WALLFLAGS:=-Wall -Wno-attributes -Wno-unused-function
# -ffp-contract=off keeps the device from fusing the interpolation into an FMA.
# The host reference does not contract, so allowing it here would give the two
# sides different rounding and could flip which XS channel is the maximum.
DEV_CFLAGS:=$(DEV_WALLFLAGS) -O2 -fenable-m3000 -ffunction-sections \
            -ffp-contract=off \
            -flax-vector-conversions ${DEV_INCLUDE_FLAGS} -Wno-unused-variable

DEV_LIBRARY_PATH:=${DEV_CC_LIB_PATH} ${HTHREADS_LIB_PATH}
DEV_LDFLAGS:=$(foreach i, ${DEV_LIBRARY_PATH}, -L${i})
DEV_LDFLAGS+= --gc-sections -T$(HTHREADS_LIB_PATH)/dsp.lds -lhthread_device \
              ${DEV_CC_LIB_PATH}/slib3000.a

# Applies to make's own recipe shells (compile and link), not to running
# ./xsbench -- set LD_LIBRARY_PATH in the job script for that.
export LD_LIBRARY_PATH := ${DEV_PRO_PATH}/third-party-lib:$(LD_LIBRARY_PATH)

###############################################################################
.PHONY: ALL clean
ALL: bin

%.dev.o: %.dev.c XSbench_header.h
	$(DEV_CC) -c $(DEV_CFLAGS) $< -o $@

%.dev.out: %.dev.o
	$(DEV_LD) $^ $(DEV_LDFLAGS) -o $@

%.dev.dat: %.dev.out
	$(DEV_MAKEDAT) -J $^

$(EXECUTABLE): $(HOS_SRC) XSbench_header.h
	${HOS_CC} -o $@ $(HOS_SRC) ${HOS_CFLAGS} ${HOS_LDFLAGS}

bin: $(EXECUTABLE) $(EXECUTABLE).dev.dat

clean:
	rm -f $(EXECUTABLE) *.dev.o *.dev.out *.dev.dat
