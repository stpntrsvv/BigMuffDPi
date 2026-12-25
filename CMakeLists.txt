cmake_minimum_required(VERSION 3.21)
if(NOT DEFINED CMAKE_TOOLCHAIN_FILE)
    set(CMAKE_TOOLCHAIN_FILE "${CMAKE_CURRENT_SOURCE_DIR}/cmake/arm.cmake")
endif()
project(BigMuffDPi LANGUAGES C ASM)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_EXECUTABLE_SUFFIX ".elf")

set(STM32CUBE_G4 "${CMAKE_CURRENT_SOURCE_DIR}/.tools/STM32CubeG4" CACHE PATH "STM32CubeG4 1.6.1")
set(drivers "${STM32CUBE_G4}/Drivers")
set(device "${drivers}/CMSIS/Device/ST/STM32G4xx")
set(templates "${device}/Source/Templates")
if(NOT EXISTS "${templates}/gcc/startup_stm32g474xx.s" OR
   NOT EXISTS "${drivers}/STM32G4xx_HAL_Driver/Inc/stm32g4xx_ll_adc.h")
    message(FATAL_ERROR "Укажите -DSTM32CUBE_G4=<каталог STM32CubeG4 с CMSIS и LL>. См. README.md")
endif()
get_filename_component(arm_bin "${CMAKE_C_COMPILER}" DIRECTORY)
find_program(arm_size arm-none-eabi-size HINTS "${arm_bin}" REQUIRED)
set(cpu -mcpu=cortex-m4 -mthumb -mfpu=fpv4-sp-d16 -mfloat-abi=hard)
set(ldscript "${CMAKE_CURRENT_SOURCE_DIR}/cmake/g474.ld")
set(chord "${CMAKE_CURRENT_SOURCE_DIR}/simulation/samples/e_major_chord/e_major_dry.wav")
set_source_files_properties(src/composed_chord_fixture.S PROPERTIES OBJECT_DEPENDS "${chord}")

add_library(startup OBJECT "${templates}/gcc/startup_stm32g474xx.s" "${templates}/system_stm32g4xx.c")
target_include_directories(startup SYSTEM PUBLIC "${drivers}/CMSIS/Include" "${device}/Include"
                           "${drivers}/STM32G4xx_HAL_Driver/Inc")
target_compile_definitions(startup PUBLIC STM32G474xx STM32G4xx STM32G4)
target_compile_options(startup PUBLIC ${cpu} -ffunction-sections -fdata-sections PRIVATE -Os)

function(firmware name)
    cmake_parse_arguments(FW "DEFAULT;WEACT;RAM" "" "SOURCES;DEFS;FLAGS" ${ARGN})
    if("PORT_CCM" IN_LIST FW_DEFS)
        set(ldscript "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ccm.ld")
    elseif("MUFF_RAM_BOOT" IN_LIST FW_DEFS AND FW_RAM)
        set(ldscript "${CMAKE_CURRENT_SOURCE_DIR}/cmake/audio_ccm.ld")
    elseif("MUFF_QUEUED" IN_LIST FW_DEFS AND FW_WEACT)
        set(ldscript "${CMAKE_CURRENT_SOURCE_DIR}/cmake/audio_ccm.ld")
    elseif(FW_RAM)
        set(ldscript "${CMAKE_CURRENT_SOURCE_DIR}/cmake/sram.ld")
    endif()
    add_executable(${name} ${FW_SOURCES})
    if(NOT FW_DEFAULT)
        set_target_properties(${name} PROPERTIES EXCLUDE_FROM_ALL TRUE)
    endif()
    target_include_directories(${name} PRIVATE include)
    target_compile_options(${name} PRIVATE -Wall -Wextra -Werror -O3 ${FW_FLAGS}
                           "$<$<COMPILE_LANGUAGE:ASM>:-Wa,-I${CMAKE_CURRENT_SOURCE_DIR}>")
    target_compile_definitions(${name} PRIVATE ${FW_DEFS})
    target_link_libraries(${name} PRIVATE startup m)
    if("MUFF_RAM_BOOT" IN_LIST FW_DEFS AND FW_RAM)
        target_link_options(${name} PRIVATE "-Wl,--defsym=__ram_boot=1")
    endif()
    target_link_options(${name} PRIVATE ${cpu} --specs=nano.specs --specs=nosys.specs
        "-T${ldscript}" -Wl,--gc-sections "-Wl,-Map=${name}.map")
    set_property(TARGET ${name} APPEND PROPERTY LINK_DEPENDS "${ldscript}")
    add_dependencies(firmware_all ${name})
    if(FW_RAM)
        target_compile_definitions(${name} PRIVATE WEACT_G474)
        return()
    endif()
    add_custom_command(TARGET ${name} POST_BUILD
        COMMAND "${CMAKE_OBJCOPY}" -O binary "$<TARGET_FILE:${name}>" "${name}.bin"
        COMMAND "${arm_size}" "$<TARGET_FILE:${name}>" BYPRODUCTS "${name}.bin" VERBATIM)
    add_custom_target(flash_${name}
        COMMAND openocd -f interface/stlink.cfg -f target/stm32g4x.cfg
        -c "adapter speed 100" -c "program {$<TARGET_FILE:${name}>} verify reset exit"
        DEPENDS ${name} USES_TERMINAL VERBATIM)
    if(FW_WEACT)
        target_compile_definitions(${name} PRIVATE WEACT_G474)
        add_custom_target(dfu_${name}
            COMMAND dfu-util -d 0483:df11 -a 0 -s 0x08000000:leave -D "${name}.bin"
            DEPENDS ${name} USES_TERMINAL VERBATIM)
    endif()
endfunction()

add_custom_target(firmware_all)
set(audio src/main.c src/audio_io.c src/audio_engine.c src/board.c)
set(dsp src/composed_frontend_benchmark.c)
set(fast -ffast-math -fno-finite-math-only -ffp-contract=fast)
set(runtime COMPOSED_PEDAL_RUNTIME COMPOSED_BDF2)
firmware(weact_audio_runtime DEFAULT WEACT SOURCES ${audio} ${dsp}
         DEFS ${runtime} MUFF_QUEUED COMPOSED_WEACT_MID FLAGS ${fast} -fstack-usage)
firmware(weact_audio_passthrough WEACT SOURCES ${audio})
firmware(nucleo_g474re SOURCES ${audio} FLAGS -Os)
firmware(fmac_benchmark SOURCES src/fmac_benchmark.c DEFS FMAC_BENCHMARK)
foreach(variant IN ITEMS base split)
    set(extra)
    set(suffix "")
    if(variant STREQUAL "split")
        set(extra COMPOSED_SLOW_SPLIT_REFRESH)
        set(suffix "_bdf2_split")
    endif()
    firmware(composed${suffix}_audio_runtime SOURCES ${audio} ${dsp}
             DEFS ${runtime} COMPOSED_RUNTIME_ZERO_INPUT ${extra} FLAGS ${fast} -fstack-usage)
endforeach()
function(composed name)
    set(sources ${dsp})
    if(COMPOSED_BLOCK_BENCHMARK IN_LIST ARGN)
        list(APPEND sources src/composed_chord_fixture.S)
    endif()
    firmware(composed_${name} SOURCES ${sources} DEFS COMPOSED_FRONTEND_BENCHMARK ${ARGN} FLAGS ${fast})
endfunction()
composed(frontend_benchmark)
composed(bdf2_benchmark COMPOSED_BDF2)
composed(block_benchmark COMPOSED_BLOCK_BENCHMARK)
composed(bdf2_block_benchmark COMPOSED_BLOCK_BENCHMARK COMPOSED_BDF2)
composed(bdf2_split_block_benchmark COMPOSED_BLOCK_BENCHMARK COMPOSED_BDF2 COMPOSED_SLOW_SPLIT_REFRESH)
include(cmake/benchmarks.cmake)

# Исполняются только из SRAM через SWD. Целей записи во Flash для них нет.
function(port_test mode)
    firmware(port_${mode} RAM SOURCES src/port_cycles.c src/audio_engine.c src/board.c ${dsp}
             DEFS ${runtime} COMPOSED_WEACT_MID ${ARGN} FLAGS ${fast} -fstack-usage)
    firmware(capture_${mode} RAM SOURCES src/port_cycles.c src/audio_engine.c src/board.c ${dsp}
             DEFS ${runtime} COMPOSED_WEACT_MID PORT_CAPTURE ${ARGN} FLAGS ${fast} -fstack-usage)
endfunction()
port_test(linear)
port_test(hold MUFF_HOLD)
port_test(trend MUFF_TREND)
port_test(dynamic MUFF_DYNAMIC_LOAD)
firmware(weact_audio_dynamic WEACT SOURCES ${audio} ${dsp}
         DEFS ${runtime} MUFF_QUEUED COMPOSED_WEACT_MID MUFF_DYNAMIC_LOAD FLAGS ${fast} -fstack-usage)
port_test(guard MUFF_DYNAMIC_LOAD MUFF_FRONT_LIMIT=0.125F)
port_test(split MUFF_DYNAMIC_LOAD COMPOSED_SLOW_SPLIT_REFRESH)
port_test(ccm MUFF_DYNAMIC_LOAD PORT_CCM)

# Общий стенд разбиения. Коэффициенты схемы загружаются через SWD.
set(tangent_dir simulation/experiments/tangent_mcu)
firmware(tangent_ccm RAM SOURCES src/board.c ${tangent_dir}/target.c ${tangent_dir}/kernel.c
         DEFS PORT_CCM FLAGS -ffp-contract=fast -fno-math-errno -fstack-usage)
firmware(tangent_active RAM SOURCES src/board.c ${tangent_dir}/target.c ${tangent_dir}/kernel.c
         DEFS PORT_CCM TANGENT_ACTIVE FLAGS -ffp-contract=fast -fno-math-errno -fstack-usage)

# Проверка сроков DMA с внутренним выходом ЦАП. Только для загрузки в ОЗУ.
firmware(muff_stream RAM SOURCES src/audio_io.c src/audio_engine.c src/board.c ${dsp}
         DEFS PORT_CCM MUFF_STREAM_TEST ${runtime} COMPOSED_WEACT_MID MUFF_DYNAMIC_LOAD
         FLAGS ${fast} -fstack-usage)

# Потоковый прогон с пополнением кольцевой очереди по SWD.
firmware(muff_long RAM SOURCES src/audio_io.c src/audio_engine.c src/board.c ${dsp}
         DEFS PORT_CCM MUFF_LONG_TEST ${runtime} COMPOSED_WEACT_MID MUFF_DYNAMIC_LOAD
         FLAGS ${fast} -fstack-usage)
target_include_directories(muff_long PRIVATE simulation/experiments/muff_long)

# Контроль ранней записи групп по восемь, длина полубуфера остаётся 32.
firmware(muff_early RAM SOURCES src/audio_io.c src/audio_engine.c src/board.c ${dsp}
         DEFS PORT_CCM MUFF_LONG_TEST MUFF_EARLY_STORE ${runtime} COMPOSED_WEACT_MID MUFF_DYNAMIC_LOAD
         FLAGS ${fast} -fstack-usage)
target_include_directories(muff_early PRIVATE simulation/experiments/muff_long)

# Снимок АЦП в DMA IRQ, расчёт в PendSV, четыре блока ЦАП.
firmware(muff_queue RAM SOURCES src/audio_io.c src/audio_engine.c src/board.c ${dsp}
         DEFS PORT_CCM MUFF_LONG_TEST MUFF_QUEUED ${runtime} COMPOSED_WEACT_MID MUFF_DYNAMIC_LOAD
         FLAGS ${fast} -fstack-usage)
target_include_directories(muff_queue PRIVATE simulation/experiments/muff_long)

# Загрузка штатным Reset_Handler из SRAM вместо Flash. ЦАП остаётся внутри МК.
foreach(model IN ITEMS runtime dynamic)
    set(extra)
    if(model STREQUAL "dynamic")
        set(extra MUFF_DYNAMIC_LOAD)
    endif()
    firmware(muff_boot_${model} RAM SOURCES ${audio} ${dsp}
             DEFS ${runtime} MUFF_QUEUED COMPOSED_WEACT_MID MUFF_RAM_BOOT ${extra}
             FLAGS ${fast} -fstack-usage)
endforeach()
