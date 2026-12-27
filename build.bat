@echo off
setlocal enabledelayedexpansion

set ROOT=%~dp0
set BUILD=%ROOT%build
set SRC=%ROOT%src

rem Every model in this list is generated, validated against the dense
rem reference, and benchmarked. The build fails on any disagreement.
set MODELS=threelink fourlink elbow stanford gantry pendulums bintree satellite fourbar rrrs slidercrank quartercar springpend halfcar hmmwv hmmwv_pitman track_min track_demo m113 track_min_ale m113_ale

rem Named models on the command line replace that list, so one model can be taken
rem through the whole pipeline on its own while it is being debugged:
rem     build.bat track_min

if not "%~1"=="" set MODELS=%*

if not exist "%BUILD%" mkdir "%BUILD%"

rem If cl.exe isn't already on PATH (e.g. not running from a Developer
rem Command Prompt), locate Visual Studio via vswhere and init the x64 tools.
where cl.exe >nul 2>nul
if errorlevel 1 (
    set "PF86=%ProgramFiles(x86)%"
    set "VSWHERE=!PF86!\Microsoft Visual Studio\Installer\vswhere.exe"
    if not exist "!VSWHERE!" (
        echo Could not find vswhere.exe. Install Visual Studio with the C++
        echo workload, or run this from a Developer Command Prompt.
        exit /b 1
    )
    for /f "usebackq tokens=*" %%i in (`"!VSWHERE!" -latest -property installationPath`) do set "VSPATH=%%i"
    if not defined VSPATH (
        echo Could not locate a Visual Studio installation via vswhere.
        exit /b 1
    )
    call "!VSPATH!\VC\Auxiliary\Build\vcvars64.bat" >nul
)

echo === Building code generator ^(src\codegen^) ===
pushd "%BUILD%"
cl /nologo /Zi /EHsc /std:c++20 /Fecodegen.exe /Fo"%BUILD%\\" "%SRC%\codegen\main.cpp"
if errorlevel 1 (
    echo Code generator build failed.
    popd
    exit /b 1
)

rem Kane expression core (src\codegen\kexpr.h): simplifier, derivatives,
rem substitution, and the emitted C itself -- kexpr_test writes a program of
rem emitted temps with the expected values baked in, which is compiled and run.
cl /nologo /EHsc /std:c++20 /Fekexpr_test.exe /Fo"%BUILD%\\" "%SRC%\codegen\kexpr_test.cpp"
if errorlevel 1 (
    echo Kane expression core test build failed.
    popd
    exit /b 1
)
"%BUILD%\kexpr_test.exe" "%BUILD%\kexpr_emit_check.c"
if errorlevel 1 (
    echo KANE EXPRESSION CORE CHECK FAILED.
    popd
    exit /b 1
)
cl /nologo /std:c17 /Fekexpr_emit_check.exe /Fo"%BUILD%\\" "%BUILD%\kexpr_emit_check.c"
if errorlevel 1 (
    echo Kane emitted-code check build failed.
    popd
    exit /b 1
)
"%BUILD%\kexpr_emit_check.exe"
if errorlevel 1 (
    echo KANE EMITTED-CODE CHECK FAILED.
    popd
    exit /b 1
)

rem ALE belt geometry and its numeric reference dynamics (src\belt): closed
rem forms, energy/momentum conservation of the reference's own equations, and
rem every 'ale' model's belt as the loader builds it.
cl /nologo /O2 /EHsc /std:c++20 /Febelt_test.exe /Fo"%BUILD%\\" "%SRC%\belt\belt_test.cpp"
if errorlevel 1 (
    echo Belt test build failed.
    popd
    exit /b 1
)
"%BUILD%\belt_test.exe" "%ROOT%models\track_min_ale.mech" "%ROOT%models\m113_ale.mech"
if errorlevel 1 (
    echo BELT REFERENCE CHECK FAILED.
    popd
    exit /b 1
)

rem Soil contact, the parts that need no vehicle (src\contact\soil_test.c, see
rem docs\soil-contact-plan.md): the heightfield surface, its tiles and files,
rem the soil column, chords of track pressed into cells, and ruts.
cl /nologo /O2 /std:c17 /Fesoil_test.exe /Fo"%BUILD%\\" "%SRC%\contact\soil_test.c"
if errorlevel 1 (
    echo Soil test build failed.
    popd
    exit /b 1
)
"%BUILD%\soil_test.exe" "%ROOT%models\courses\rolling.ground"
if errorlevel 1 (
    echo SOIL CHECK FAILED.
    popd
    exit /b 1
)
popd

for %%M in (%MODELS%) do (
    call :valbench %%M
    if errorlevel 1 exit /b 1
)

echo === Building legacy numeric implementation ^(src\numeric^) ===
pushd "%BUILD%"
cl /nologo /Zi /std:c17 /Fenumeric.exe /Fo"%BUILD%\\" "%SRC%\numeric\main.c"
if errorlevel 1 (
    echo Legacy numeric build failed - this path is known WIP, see README.md.
)
popd

echo === Done. Artifacts and generated sources are in .\build ===
goto :eof

rem ---------------------------------------------------------------------------
rem valbench <name>: generate dynamics_<name>.c from models\<name>.mech,
rem validate it against the dense reference, and benchmark it.
rem ---------------------------------------------------------------------------
:valbench
rem Models with an ALE belt (named *_ale) take their own path, below.
set "MNAME=%1"
if "!MNAME:~-4!"=="_ale" (
    call :valale %1
    exit /b !errorlevel!
)
echo === %1: generate, validate, benchmark ===
pushd "%BUILD%"
"%BUILD%\codegen.exe" "%ROOT%models\%1.mech" dynamics_%1.c
if errorlevel 1 (
    echo Code generation failed for %1.
    popd
    exit /b 1
)
cl /nologo /Zi /std:c17 /Fevalidate_%1.exe /Fo"%BUILD%\\" "%SRC%\validate\main.c" "%BUILD%\dynamics_%1.c"
if errorlevel 1 (
    echo Validation build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\validate_%1.exe" "%ROOT%models\%1.mech"
if errorlevel 1 (
    echo VALIDATION FAILED: dynamics_%1.c disagrees with the dense reference.
    popd
    exit /b 1
)
cl /nologo /O2 /std:c17 /Febench_%1.exe /Fo"%BUILD%\\" "%SRC%\bench\main.c" "%BUILD%\dynamics_%1.c"
if errorlevel 1 (
    echo Benchmark build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\bench_%1.exe" "%ROOT%models\%1.mech"
rem Track contact force law (src\contact): internal-wrench balance, purity,
rem smoothness, the tooth law, and the design-pose regression. Links no
rem generated code -- it tests the force producer, not the dynamics -- so it
rem runs on every model; ones without a band assert they produce no forces.
cl /nologo /O2 /std:c17 /Fecontact_%1.exe /Fo"%BUILD%\\" "%SRC%\contact\main.c"
if errorlevel 1 (
    echo Contact test build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\contact_%1.exe" "%ROOT%models\%1.mech"
if errorlevel 1 (
    echo CONTACT CHECK FAILED for %1.
    popd
    exit /b 1
)
rem Trajectory checks (src\sim): properties no fixed-state comparison can see --
rem that qd really is dq/dt, that the quaternion update is right, and that the
rem energy error is first order in dt. Unlike the benchmark above, this one's
rem exit code IS checked: it is a gate, not a measurement.
cl /nologo /O2 /std:c17 /Fesim_%1.exe /Fo"%BUILD%\\" "%SRC%\sim\main.c" "%BUILD%\dynamics_%1.c"
if errorlevel 1 (
    echo Sim build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\sim_%1.exe" "%ROOT%models\%1.mech"
if errorlevel 1 (
    echo SIM CHECK FAILED for %1.
    popd
    exit /b 1
)
rem The shoe band over the same rolling heightfield as m113_ale below.
if /i "%1"=="m113" (
    "%BUILD%\sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\rolling.ground" --drive 1500 --time 8
    if errorlevel 1 (
        echo ROLLING COURSE FAILED for %1.
        popd
        exit /b 1
    )
    rem And over ground that yields, leaving its rut depths for m113_ale's.
    for %%S in (loam clay sand) do (
        "%BUILD%\sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\%%S.ground" --drive 1500 --time 8 --save-ruts "%BUILD%\ruts_%%S.txt"
        if errorlevel 1 (
            echo SOIL COURSE %%S FAILED for %1.
            popd
            exit /b 1
        )
    )
    rem Drawbar pull against slip, percent, on the same soils (src\sim\drawbar.h),
    rem leaving it for m113_ale's.
    for %%S in (loam clay sand) do for %%P in (0 5 20 40) do (
        "%BUILD%\sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\%%S.ground" --slip %%P --save-pull "%BUILD%\pull_%%S_%%P.txt"
        if errorlevel 1 (
            echo DRAWBAR PULL on %%S at %%P%%%% slip FAILED for %1.
            popd
            exit /b 1
        )
    )
)
popd
exit /b 0

rem ---------------------------------------------------------------------------
rem valale <name>: a model with ALE belts. Generate it and check it against
rem src\belt\belt_validate.cpp -- the dense tree plus each belt's numeric
rem reference -- instead of src\validate, whose dense reference has no belt.
rem src\sim\main.c and src\bench do not handle belts; belt_sim does.
rem The stack: a belt's generated function keeps its temporaries there, over 1 MB
rem of them for m113_ale.
rem ---------------------------------------------------------------------------
:valale
echo === %1: generate, validate against the belt reference ===
pushd "%BUILD%"
"%BUILD%\codegen.exe" "%ROOT%models\%1.mech" dynamics_%1.c
if errorlevel 1 (
    echo Code generation failed for %1.
    popd
    exit /b 1
)
cl /nologo /O2 /EHsc /std:c++20 /Febelt_validate_%1.exe /Fo"%BUILD%\\" "%SRC%\belt\belt_validate.cpp" "%BUILD%\dynamics_%1.c" /link /STACK:16777216
if errorlevel 1 (
    echo Belt validation build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\belt_validate_%1.exe" "%ROOT%models\%1.mech"
if errorlevel 1 (
    echo VALIDATION FAILED: dynamics_%1.c disagrees with the belt reference.
    popd
    exit /b 1
)
rem Belt contact in the loop (src\sim\belt_sim.c): settle on the model's own
rem ground, the load must carry the weight and the unpowered hull stay put.
rem Links the dynamics object the validation build just compiled.
cl /nologo /O2 /std:c17 /Febelt_sim_%1.exe /Fo"%BUILD%\\" "%SRC%\sim\belt_sim.c" "%BUILD%\dynamics_%1.obj" /link /STACK:16777216
if errorlevel 1 (
    echo Belt sim build failed for %1.
    popd
    exit /b 1
)
"%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech"
if errorlevel 1 (
    echo BELT SIM CHECK FAILED for %1.
    popd
    exit /b 1
)
rem m113_ale must also climb the 0.3 m step on the torque the shoe band needs,
rem 1500 N.m, with its energy ledger closed. It stalled there until the ground
rem law was sampled along the belt and the pad offset made an exact potential
rem (src\contact\belt_contact.h); either regression stops it on the lip.
if /i "%1"=="m113_ale" (
    "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\step.ground" --drive 1500 --time 8 --print 2 --reach 5
    if errorlevel 1 (
        echo BELT STEP CLIMB FAILED for %1.
        popd
        exit /b 1
    )
    rem And drive over rolling ground given as height posts, on soil cells.
    "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\rolling.ground" --drive 1500 --time 8 --print 2 --reach 15
    if errorlevel 1 (
        echo BELT ROLLING COURSE FAILED for %1.
        popd
        exit /b 1
    )
    rem Ground that yields: three passes in one rut, against the shoe band's from
    rem the m113 run above; a turn, which presses new ground at the belts' sides;
    rem and rolling ground of the same soil.
    for %%S in (loam clay sand) do (
        "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\%%S.ground" --drive 1500 --time 8 --print 4 --passes 3 --match-ruts "%BUILD%\ruts_%%S.txt"
        if errorlevel 1 (
            echo BELT SOIL COURSE %%S FAILED for %1.
            popd
            exit /b 1
        )
    )
    rem Drawbar pull against slip, percent; at 20 against the shoe band's, which
    rem the belt may pull 15%% more than, and on sand 20 (src\sim\drawbar.h). At 5
    rem on sand 5 cm cells are too coarse: docs\soil-contact-plan.md, "Soil parameters".
    for %%S in (loam clay sand) do (
        set "LIMIT=15"
        if "%%S"=="sand" set "LIMIT=20"
        for %%P in (0 5 40) do (
            set "CELLS=0.05"
            if "%%S %%P"=="sand 5" set "CELLS=0.035"
            "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\%%S.ground" --slip %%P --print 5 --cells !CELLS!
            if errorlevel 1 (
                echo BELT DRAWBAR PULL on %%S at %%P%%%% slip FAILED for %1.
                popd
                exit /b 1
            )
        )
        "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\%%S.ground" --slip 20 --print 5 --match-pull "%BUILD%\pull_%%S_20.txt" --pull-limit !LIMIT!
        if errorlevel 1 (
            echo BELT DRAWBAR PULL on %%S at 20%%%% slip FAILED for %1.
            popd
            exit /b 1
        )
    )
    "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\loam.ground" --drive 1500 --steer 6000 --time 6 --print 2
    if errorlevel 1 (
        echo BELT TURN ON SOIL FAILED for %1.
        popd
        exit /b 1
    )
    "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\rolling_loam.ground" --drive 2500 --time 8 --print 2 --reach 20
    if errorlevel 1 (
        echo BELT ROLLING SOIL FAILED for %1.
        popd
        exit /b 1
    )
    rem The interface for a game engine (src\engine): the same vehicle through it, held
    rem to the path belt_sim leaves; its time per step; and save and restore.
    cl /nologo /O2 /c /std:c17 /Fo"%BUILD%\\" "%SRC%\engine\track_engine.c"
    if errorlevel 1 (
        echo Engine interface build failed for %1.
        popd
        exit /b 1
    )
    cl /nologo /O2 /EHsc /std:c++20 /Feengine_test_%1.exe /Fo"%BUILD%\\" "%SRC%\engine\engine_test.cpp" "%BUILD%\track_engine.obj" "%BUILD%\dynamics_%1.obj" /link /STACK:16777216
    if errorlevel 1 (
        echo Engine test build failed for %1.
        popd
        exit /b 1
    )
    "%BUILD%\belt_sim_%1.exe" "%ROOT%models\%1.mech" --ground "%ROOT%models\courses\loam.ground" --drive 1500 --steer 3000 --time 3 --save-path "%BUILD%\path_%1.txt"
    if errorlevel 1 (
        echo BELT PATH FOR THE ENGINE TEST FAILED for %1.
        popd
        exit /b 1
    )
    "%BUILD%\engine_test_%1.exe" "%ROOT%models\%1.mech" "%ROOT%models\courses" "%BUILD%\path_%1.txt"
    if errorlevel 1 (
        echo ENGINE INTERFACE CHECK FAILED for %1.
        popd
        exit /b 1
    )
)
popd
exit /b 0
