#!/usr/bin/perl
#  Copyright (C) 2002 Regents of the University of Michigan, 
#  portions used with permission 
#  For more information, see http://csem.engin.umich.edu/tools/swmf

# Allow in-place editing
$^I = "";

# Add local directory to search
push @INC, ".";

use strict;
use File::Copy qw(copy);

our $Component       = 'PC';
our $Code            = 'FLEKS';
our $MakefileDefOrig = 'Makefile.def.FLEKS';
our $MakefileConf    = 'Makefile.conf';
our @Arguments       = @ARGV;

my $config     = "share/Scripts/Config.pl";
my $ConstantsFile = "include/Constants.h";
my $UserSourceFile = "include/UserSource.h";
my $UserSourceDir = "userfiles";

if (@Arguments == 1 and $Arguments[0] eq "-u") {
    &print_user_source_options;
    exit 0;
}

my $GITDIR = "git\@github.com:SWMFsoftware";

if (not -f $config and not -f "../../$config"){
    # Stand-alone
    if (not -f $config) {
        print "--- Cloning SWMFsoftware/share ---\n";
        if (-d "share") {
            system("git clone $GITDIR/share share_tmp && cp -rp share_tmp/. share/ && rm -rf share_tmp") == 0 or die "Error: could not clone share\n";
        } else {
            system("git clone $GITDIR/share") == 0 or die "Error: could not clone share\n";
        }
    }
    if (not -d "util") {
        print "--- Cloning SWMFsoftware/util ---\n";
        system("git clone $GITDIR/util") == 0 or die "Error: could not clone util\n";
    }
}

if (-f $config and not -d "util/AMREX" and
    not grep { /^-(uninstall|h(elp)?)$/i } @Arguments) {
    print "--- Cloning SWMFsoftware/AMREX ---\n";
    system("git clone $GITDIR/AMREX util/AMREX") == 0 or die "Error: could not clone AMREX\n";
}

my $AmrexDir = (-f $config) ? "util/AMREX" : "../../util/AMREX";
if (-f "Makefile.def" and not grep { /^-install(=s)?$/i } @Arguments) {
    if (open(my $mf, "<", "Makefile.def")) {
        while (<$mf>) {
            if (/^\s*include\s+(.*)\/Makefile\.def\s*$/) {
                $AmrexDir = "$1/util/AMREX" if -d "$1/util/AMREX";
                last;
            }
        }
        close $mf;
    }
}

# GPU (CUDA) and CPU OpenMP builds. -cuda[=ARCH] links FLEKS with a CUDA build
# of AMReX (InstallDir<N>D_cuda), -openmp with an OpenMP build
# (InstallDir<N>D_omp), and -nocuda / -noopenmp with the serial CPU build
# (InstallDir<N>D). AMReX compilation is deferred to 'make'; Config.pl records
# the target by pointing util/AMREX/InstallDir at InstallDir<N>D[_omp|_cuda].
my $NewCuda;
my $CudaArch;
my $NewOmp;
my ($AmrexDimArg, $UseCuda, $UseOmp) = &detect_amrex_state($AmrexDir);
foreach (@Arguments){
    if(/^-cuda(?:=([\d,]+))?$/i){ $NewCuda = 1; $CudaArch = $1 if defined $1; }
    if(/^-nocuda$/i)            { $NewCuda = 0; }
    if(/^-openmp$/i)            { $NewOmp  = 1; }
    if(/^-noopenmp$/i)          { $NewOmp  = 0; }
    if(/^-compiler=.*,nvcc$/i)  { $NewCuda = 1; }
}
die "Error: -cuda and -openmp cannot be enabled at the same time.\n"
    if $NewCuda and $NewOmp;
@Arguments = grep { !/^-(no)?(cuda(=\S+)?|openmp)$/i } @Arguments;
if (defined $NewCuda) {
    $UseCuda = $NewCuda;
    $UseOmp = 0 if $UseCuda;
}
if (defined $NewOmp) {
    $UseOmp = $NewOmp;
    $UseCuda = 0 if $UseOmp;
}

my $HasDimArg = scalar grep { /^-amrex(2d|3d)?$/i } @Arguments;
foreach (@Arguments){
    if (/^-amrex(2d|3d)?$/i){
        $AmrexDimArg = lc($1 || "3d");
        last;
    }
}
# Strip -amrex* before delegating to share/Scripts/Config.pl so AMReX is not
# compiled during Config.pl; AMReX compilation is deferred to 'make'.
@Arguments = grep { !/^-amrex(2d|3d)?$/i } @Arguments;

my $HadMakefileConf = (-f $MakefileConf) ? 1 : 0;
my $WasInstall = (!$HadMakefileConf or
                  scalar grep { /^-install(=.*)?$/i } @Arguments) ? 1 : 0;

if(-f $config){
    push @Arguments, "-show" unless @ARGV;
    push @Arguments, "-nodebug", "-install" unless -f $MakefileConf;
    require $config;
}else{
    my $IsInstall = 0;
    foreach (@Arguments) {
        if (/^-install$/) {
            $_ = "-install=c";
        }
        $IsInstall = 1 if /^-install(=.*)?$/;
    }
    push @Arguments, "-install=c" unless -f $MakefileConf or $IsInstall;
    require "../../$config";
}

# These are inherited from $config
our %Remaining;   # Arguments not handled by share/Scripts/Config.pl
our $Show;
our $Help;
our $ERROR;
our $WARNING;

if (-f $MakefileConf and not $Help) {
    if (-d $AmrexDir) {
        &enable_amrex_conf();

        my $curIsNvcc = &conf_uses_nvcc();
        if ($UseCuda) {
            if (defined $NewCuda or defined $CudaArch or !$curIsNvcc) {
                &set_c_compiler_conf("nvcc", $CudaArch, 0);
            }
        } elsif (defined $NewCuda and !$UseCuda) {
            &set_c_compiler_conf("gcc_mpicc", undef, $UseOmp);
        } elsif (defined $NewOmp) {
            if ($curIsNvcc) {
                &set_c_compiler_conf("gcc_mpicc", undef, $UseOmp);
            } else {
                &set_openmp_conf($UseOmp);
            }
        }

        if ($WasInstall or $HasDimArg or defined $NewCuda or defined $NewOmp or
            (not -e "$AmrexDir/InstallDir" and not -l "$AmrexDir/InstallDir")) {
            &link_amrex($AmrexDimArg, $UseCuda, $UseOmp);
        }
    } elsif (-f $config) {
        die "Error: AMReX does not exist!\n";
    } else {
        warn "$WARNING AMReX directory '$AmrexDir' does not exist; skipping AMReX setup.\n";
    }
}

my $AmrexDim;

my $nLevMax=1;
my $NewLevMax;
my $NewUserSource;
my $ListUserSources;
my $VerboseGmres;
my $SimdFlags;
my $UseMiCoupling;

foreach (@Arguments){
     if(/^-s$/)                 {$Show=1;       next};
     if(/^-h$/)                 {$Help=1;       next};     
     if(/^-lev$/)               {$NewLevMax=1;  next};
     if(/^-lev=(.*)$/)          {$NewLevMax=$1; next};
     if(/^-u$/)                 {$ListUserSources=1; next};
     if(/^-u=(.*)$/)            {$NewUserSource=$1; next};
     if(/^-debug$/i)            {$VerboseGmres="yes"; next};
     if(/^-nodebug$/i)          {$VerboseGmres="no";  next};
     if(/^-simd(?:=(\S+))?$/i)  {$SimdFlags = defined($1) ? $1 : "yes"; next};
     if(/^-nosimd$/i)           {$SimdFlags="no";  next};
     if(/^-mi$/i)               {$UseMiCoupling="yes"; next};
     if(/^-nomi$/i)             {$UseMiCoupling="no";  next};
     warn "WARNING: Unknown flag $_\n" if $Remaining{$_};
}

die "$ERROR -u input should use letters, numbers, or underscores.\n"
    . &get_user_source_options_text
    if defined $NewUserSource and $NewUserSource !~ /^[A-Za-z0-9_]+$/;

my $AmrexComp;
my $AmrexDebug;
my $AmrexTinyProfile;
my $AmrexInstalled = 0;

if ($ListUserSources) {
    &print_user_source_options;
    exit 0;
}

# Under nvcc, clear host-only SIMD_FLAGS unless the user explicitly passed -simd.
if ($UseCuda and not defined $SimdFlags and (defined $NewCuda or $WasInstall)) {
    $SimdFlags = "no";
} elsif (defined $NewCuda and !$UseCuda and not defined $SimdFlags) {
    $SimdFlags = "yes";
}

&get_settings;

# During install, seed a local UserSource.h from the default template only if
# the user did not select one and no local UserSource.h exists yet.
if (!defined $NewUserSource && !-f $UserSourceFile &&
    scalar grep { /^-install(=.*)?$/ } @Arguments) {
    $NewUserSource = "Default";
}

&set_user_source if defined $NewUserSource;

&set_grid if $NewLevMax and $NewLevMax ne $nLevMax;

&set_verbose_gmres if defined $VerboseGmres;

&set_simd_flags if defined $SimdFlags;

&set_mi_coupling if defined $UseMiCoupling;

&print_help if $Help;

&show_settings if $Show;

exit 0;
#############################################################################

sub get_settings{
    $AmrexInstalled = (-e "${AmrexDir}/InstallDir/lib/libamrex.a" and
                       -f "${AmrexDir}/InstallDir/include/AMReX_Config.H") ? 1 : 0;

    if ($AmrexInstalled) {
        my $AmrexMakefile = "${AmrexDir}/GNUmakefile";
        if (open(FILE, $AmrexMakefile)) {
            while(<FILE>){
                next if /^\s*!/; # skip commented out lines
                $AmrexComp = $1 if /^COMP\s*=\s*(\S*)/i;
            }
            close FILE;
        }

        $AmrexDebug = "False";
        $AmrexTinyProfile = "False";
        my $AmrexConfig = "${AmrexDir}/InstallDir/include/AMReX_Config.H";
        open(FILE, $AmrexConfig) or warn "$WARNING could not open $AmrexConfig \n";
        while(<FILE>){
            $AmrexDebug = "True" if /^#define AMREX_DEBUG/i;
            $AmrexTinyProfile = "True" if /^#define AMREX_TINY_PROFILING/i;
            $AmrexDim = $1 if /^#define AMREX_SPACEDIM (\S*)/i;
        }
        close FILE;
    }

    system("make", "-s", $ConstantsFile) == 0
        or die "$ERROR could not create $ConstantsFile\n";
    open(FILE, $ConstantsFile) or die "$ERROR could not open $ConstantsFile\n";
    while(<FILE>){
        $nLevMax = $2 if /\b(nLevMax\s*=\s*)(\d+)/i;
    }
    close FILE;
}
################################################################################
sub set_grid{
    $nLevMax = $NewLevMax if $NewLevMax;

    @ARGV = ($ConstantsFile);
    while(<>){
        s/\b(nLevMax\s*=[^0-9]*)(\d+)/$1$nLevMax/i;
        print;
    }
}
################################################################################
sub set_verbose_gmres{
    # Set the verbose GMRES residual logging flag in src/Makefile:
    #   -debug   -> VERBOSE_GMRES = -DGMRES_VERBOSE (log residual of every matvec)
    #   -nodebug -> VERBOSE_GMRES is empty (only iteration count + final residual)
    my $VERBOSE_GMRES = "";
    $VERBOSE_GMRES = '-DGMRES_VERBOSE' if $VerboseGmres eq "yes";

    print "Setting verbose GMRES logging to '$VerboseGmres' in src/Makefile\n";

    @ARGV = ("src/Makefile");
    while(<>){
        s/^(\s*VERBOSE_GMRES\s*=).*/$1 $VERBOSE_GMRES/;
        print;
    }
}
################################################################################
sub set_simd_flags{
    # Set SIMD compiler flags in src/Makefile:
    #   -simd        -> SIMD_FLAGS = -march=native -fopenmp-simd (default)
    #   -simd=ARCH   -> SIMD_FLAGS = -march=ARCH -fopenmp-simd
    #   -nosimd      -> SIMD_FLAGS is empty
    my $SIMD_FLAGS = "";
    if ($SimdFlags eq "yes") {
        $SIMD_FLAGS = '-march=native -fopenmp-simd';
    } elsif ($SimdFlags ne "no") {
        $SIMD_FLAGS = "-march=$SimdFlags -fopenmp-simd";
    }

    print "Setting SIMD flags to '$SIMD_FLAGS' in src/Makefile\n";

    @ARGV = ("src/Makefile");
    while(<>){
        s/^(\s*SIMD_FLAGS\s*=).*/$1 $SIMD_FLAGS/;
        print;
    }
}
################################################################################
sub set_mi_coupling{
    # Toggle the self-contained MI coupling module in src/Makefile:
    #   -mi   -> USE_MI_COUPLING = yes (-D_MI_COUPLING_, compiles src/mi/*.cpp)
    #   -nomi -> USE_MI_COUPLING = no  (default)
    print "Setting MI coupling to '$UseMiCoupling' in src/Makefile\n";

    @ARGV = ("src/Makefile");
    while(<>){
        s/^(\s*USE_MI_COUPLING\s*=).*/$1 $UseMiCoupling/;
        print;
    }
}
################################################################################
sub get_mi_coupling_info{
    open(my $file, "<", "src/Makefile") or return "no";
    while (<$file>) {
        if (/^\s*USE_MI_COUPLING\s*=\s*(\S+)/) {
            close $file;
            return $1;
        }
    }
    close $file;
    return "no";
}
################################################################################
sub set_user_source{
    my $sourceFile = "$UserSourceDir/${NewUserSource}Source.h";

    die "$ERROR could not find $sourceFile\n" . &get_user_source_options_text
        unless -f $sourceFile;

    copy($sourceFile, $UserSourceFile)
        or die "$ERROR could not copy $sourceFile to $UserSourceFile: $!\n";
}
################################################################################
sub print_user_source_options{
    print &get_user_source_options_text;
}
################################################################################
sub get_user_source_options_text{
    my $text = "Available user source options:\n";

    my @sourceFiles = sort glob("$UserSourceDir/*Source.h");
    unless (@sourceFiles) {
        return $text . "  None found in $UserSourceDir\n";
    }

    foreach my $sourceFile (@sourceFiles) {
        my $name = $sourceFile;
        $name =~ s#^\Q$UserSourceDir\E/##;
        $name =~ s/Source\.h$//;
        $text .= "  $name\n";
    }

    return $text;
}
################################################################################
sub show_settings{
    &get_settings;

    if ($AmrexInstalled) {
        print "AMReX: compiler     = " . (defined $AmrexComp ? $AmrexComp : "unknown") . " \n";
        print "AMReX: debug        = $AmrexDebug \n";
        print "AMReX: nDim         = $AmrexDim \n";
        print "AMReX: nLevMax      = $nLevMax \n";
        print "AMReX: tiny profile = $AmrexTinyProfile \n";
        print "AMReX: OpenMP       = " .
            (&amrex_uses_omp("$AmrexDir/InstallDir") ? "True" : "False") . " \n";
        print "AMReX: GPU          = " .
            (&amrex_uses_cuda("$AmrexDir/InstallDir") ? "CUDA" : "none") . " \n";
    } else {
        my $target = (-l "$AmrexDir/InstallDir")
            ? readlink("$AmrexDir/InstallDir") : "not configured";
        print "AMReX: not installed yet (target: $target; run 'make' to compile)\n";
        print "AMReX: nLevMax      = $nLevMax \n";
    }
    print "User Source         = " . &get_user_source_info . " \n";
    print "MI Coupling         = " . &get_mi_coupling_info . " \n";
}
################################################################################
sub get_user_source_info{
    open(my $file, "<", $UserSourceFile)
        or return "Unavailable ($UserSourceFile not found)";

    local $/;
    my $content = <$file>;
    close $file;

    if($content =~ /\binfo\s*=\s*"((?:\\.|[^"\\])*)"\s*;/s){
        my $info = $1;
        $info =~ s/\\(["\\])/$1/g;
        return $info;
    }

    return "Unavailable (info not set in $UserSourceFile)";
}
################################################################################
sub amrex_uses_cuda{
    # True if the AMReX installation in directory $_[0] was built with CUDA.
    my $config = "$_[0]/include/AMReX_Config.H";
    open(my $file, "<", $config) or return 0;
    my $useCuda = grep { /^#define\s+AMREX_USE_CUDA\s+1/ } <$file>;
    close $file;
    return $useCuda;
}
################################################################################
sub amrex_uses_omp{
    # True if the AMReX installation in directory $_[0] was built with OpenMP.
    my $config = "$_[0]/include/AMReX_Config.H";
    open(my $file, "<", $config) or return 0;
    my $useOmp = grep { /^#define\s+AMREX_USE_OMP\s+1/ } <$file>;
    close $file;
    return $useOmp;
}
################################################################################
sub target_makefile_conf{
    my $conf = $MakefileConf;
    if (-f $conf and open(my $fh, "<", $conf)) {
        while (<$fh>) {
            if (/^\s*include\s+(.*Makefile\.conf)\s*$/) {
                $conf = $1 if -f $1;
                last;
            }
        }
        close $fh;
    }
    return $conf;
}
################################################################################
sub detect_amrex_state{
    my ($amrexDir) = @_;
    my ($dimArg, $useCuda, $useOmp) = ("3d", 0, 0);

    if (-l "$amrexDir/InstallDir") {
        my $target = readlink("$amrexDir/InstallDir");
        if (defined $target and $target =~ /InstallDir(\d+)D(?:_(cuda|omp))?\/?$/i) {
            $dimArg  = "${1}d";
            $useCuda = (defined $2 and lc($2) eq "cuda") ? 1 : 0;
            $useOmp  = (defined $2 and lc($2) eq "omp")  ? 1 : 0;
            return ($dimArg, $useCuda, $useOmp);
        }
    }

    my $amrexConfig = "$amrexDir/InstallDir/include/AMReX_Config.H";
    if (-f $amrexConfig and open(my $fh, "<", $amrexConfig)) {
        while (<$fh>) {
            $dimArg  = "${1}d" if /^#define\s+AMREX_SPACEDIM\s+(\d+)/i;
            $useCuda = 1       if /^#define\s+AMREX_USE_CUDA\s+1/;
            $useOmp  = 1       if /^#define\s+AMREX_USE_OMP\s+1/;
        }
        close $fh;
        return ($dimArg, $useCuda, $useOmp);
    }

    if (-f $MakefileConf) {
        $useCuda = &conf_uses_nvcc();
        $useOmp  = &conf_uses_omp() unless $useCuda;
    }
    return ($dimArg, $useCuda, $useOmp);
}
################################################################################
sub conf_uses_nvcc{
    my $conf = &target_makefile_conf();
    return 0 unless -f $conf and open(my $fh, "<", $conf);
    my $isNvcc = grep { /^\s*C_COMPILER_NAME\s*=\s*nvcc\b/ } <$fh>;
    close $fh;
    return $isNvcc ? 1 : 0;
}
################################################################################
sub detect_cuda_arch{
    # Compute capability of the local GPU, or 80 if there is none. Matches
    # the fallback in tools/build_amrex.sh so FLEKS and AMReX agree.
    my $arch = `nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1`;
    $arch =~ tr/0-9//cd;
    return $arch ne "" ? $arch : "80";
}
################################################################################
sub conf_uses_omp{
    my $conf = &target_makefile_conf();
    return 0 unless -f $conf and open(my $fh, "<", $conf);
    my $isOmp = grep { /^\s*OPENMPFLAG\s*=/ } <$fh>;
    close $fh;
    return $isOmp ? 1 : 0;
}
################################################################################
sub enable_amrex_conf{
    # Ensure AMREXLIB and AMREXSEARCH (and ${AMREXLIB} in Lflag) are present
    # in Makefile.conf without triggering share/Scripts/Config.pl's AMReX build,
    # and ensure LINK.cpp uses ${COMPILE.mpicxx} rather than plain ${COMPILE.c}
    # so MPI C++ executables link cleanly without editing share/build/*.
    my $targetConf = &target_makefile_conf();
    return unless -f $targetConf;

    open(my $fh, "<", $targetConf) or return;
    my @lines = <$fh>;
    close $fh;

    my $hasAmrex    = grep { /^\s*AMREXLIB\s*=/ } @lines;
    my $needsLinkFix = grep { /^LINK\.cpp\s*=\s*\$\{COMPILE\.c\}/ } @lines;
    return if $hasAmrex and !$needsLinkFix;

    my $amrexDef = "# AMREX library definitions\n" .
                   "AMREXLIB     = -L\${UTILDIR}/AMREX/InstallDir/lib -lamrex\n" .
                   "AMREXSEARCH  = -I\${UTILDIR}/AMREX/InstallDir/include\n";

    @ARGV = ($targetConf);
    while (<>) {
        if (!$hasAmrex) {
            if (/^Lflag\s+/ and !/\$\{AMREXLIB\}/) {
                s/^(Lflag\s+.*?)\$\{CPPLIB\}/$1\$\{AMREXLIB\} \$\{CPPLIB\}/ or
                    s/^(Lflag\s+.*)/$1 \$\{AMREXLIB}/;
            }
            $_ .= $amrexDef if /-lNOMPI/;
        }
        s/^LINK\.cpp\s*=\s*\$\{COMPILE\.c\}.*/LINK.cpp = \${COMPILE.mpicxx}/;
        print;
    }
}
################################################################################
sub set_openmp_conf{
    my ($useOmp) = @_;
    my $targetConf = &target_makefile_conf();
    return unless -f $targetConf;
    @ARGV = ($targetConf);
    while (<>) {
        s/^#(OPENMPFLAG\s*=)/$1/ if $useOmp;
        s/^(OPENMPFLAG\s*=)/#$1/ if !$useOmp;
        print;
    }
}
################################################################################
sub set_c_compiler_conf{
    my ($comp, $cudaArchArg, $useOmp) = @_;
    my $cMake = (-f "share/build/Makefile.$comp")
        ? "share/build/Makefile.$comp" : "../../share/build/Makefile.$comp";
    my $targetConf = &target_makefile_conf();
    return unless -f $targetConf and -f $cMake;
    my $mpicxxShow = `mpicxx -show 2>/dev/null`;
    my $hasNvc = ($comp eq "nvcc") ? (system("command -v nvc >/dev/null 2>&1") == 0) : 1;
    my ($cudaArch, @genCode);
    if ($comp eq "nvcc" and (not defined $cudaArchArg or $cudaArchArg eq "")) {
        $cudaArchArg = &detect_cuda_arch();
        print "Setting CUDA_ARCH to $cudaArchArg in Makefile.conf\n";
    }
    if ($comp eq "nvcc") {
        $cudaArch = $cudaArchArg;
        @genCode = map { "--generate-code arch=compute_${_},code=sm_${_}" }
                       split(/,/, $cudaArchArg);
    }
    my ($skip, $isDebug) = (0, 0);
    @ARGV = ($targetConf);
    while (<>) {
        $isDebug = 1 if !$skip and /^\s*DEBUG\s*=\s*\$\{DEBUGFLAG\}/;
        if (!$skip and defined $useOmp) {
            s/^#(OPENMPFLAG\s*=)/$1/ if $useOmp;
            s/^(OPENMPFLAG\s*=)/#$1/ if !$useOmp;
        }
        if (/^# C language related part of Makefile\.conf:/) {
            $skip = 1;
            open(my $f, "<", $cMake) or die "$ERROR could not open $cMake\n";
            while (my $line = <$f>) {
                if ($line =~ /^CPPLIB/) {
                    $line =~ s/ -lmpi_cxx// if $mpicxxShow !~ /-lmpi_cxx/;
                    $line =~ s/ -lmpi\+\+// if $mpicxxShow !~ /-lmpi\+\+/;
                }
                $line =~ s/^COMPILE\.c\s*=\s*nvc\b/COMPILE.c     = gcc/ if $comp eq "nvcc" and !$hasNvc;
                $line =~ s/^LINK\.cpp\s*=\s*\$\{COMPILE\.c\}.*/LINK.cpp = \${COMPILE.mpicxx}/;
                $line =~ s/^#(DEBUGC\s*=)/$1/ if $isDebug;
                $line =~ s/^CUDA_ARCH\s*:=.*/CUDA_ARCH := $cudaArch/ if defined $cudaArch;
                $line =~ s/--generate-code\s+\S+/join(" ", @genCode)/e if @genCode;
                print $line;
            }
            close $f;
        }
        print unless $skip;
    }
}
################################################################################
sub link_amrex{
    # Point $AmrexDir/InstallDir to the serial CPU, OpenMP CPU, or CUDA AMReX
    # directory without compiling AMReX (compilation is deferred to 'make').
    my ($dimArg, $useCuda, $useOmp) = @_;
    my $nDim = substr($dimArg, 0, 1);
    my $InstallDir = $useCuda ? "InstallDir${nDim}D_cuda"
                   : $useOmp  ? "InstallDir${nDim}D_omp"
                              : "InstallDir${nDim}D";

    my $prevTarget = (-l "$AmrexDir/InstallDir") ? readlink("$AmrexDir/InstallDir") : "";

    # If InstallDir is a real directory (e.g. from a CI cache), keep it only
    # when it already matches the requested (dim, cuda, omp) variant.
    my $keepRealDir = 0;
    if (-d "$AmrexDir/InstallDir" and not -l "$AmrexDir/InstallDir") {
        my $cfg = "$AmrexDir/InstallDir/include/AMReX_Config.H";
        if (-f $cfg and -e "$AmrexDir/InstallDir/lib/libamrex.a") {
            my $curDim = 0;
            if (open(my $fh, "<", $cfg)) {
                while (<$fh>) {
                    $curDim = $1 if /^#define\s+AMREX_SPACEDIM\s+(\d+)/i;
                }
                close $fh;
            }
            my $curCuda = &amrex_uses_cuda("$AmrexDir/InstallDir") ? 1 : 0;
            my $curOmp  = &amrex_uses_omp("$AmrexDir/InstallDir")  ? 1 : 0;
            $keepRealDir = 1 if ($curDim == $nDim and $curCuda == ($useCuda ? 1 : 0) and $curOmp == ($useOmp ? 1 : 0));
        }
    }

    if (!$keepRealDir) {
        if (-d "$AmrexDir/InstallDir" and not -l "$AmrexDir/InstallDir") {
            system("rm -rf $AmrexDir/InstallDir") == 0
                or die "$ERROR could not replace $AmrexDir/InstallDir\n";
        }
        system("cd $AmrexDir && rm -f InstallDir && ln -s $InstallDir InstallDir") == 0
            or die "$ERROR could not link $AmrexDir/InstallDir to $InstallDir\n";
    }

    if ((defined $NewCuda or defined $NewOmp) and $HadMakefileConf) {
        system("make -s clean");
    }

    my $label = $useCuda ? "CUDA" : ($useOmp ? "OpenMP CPU" : "CPU");
    if (-e "$AmrexDir/InstallDir/lib/libamrex.a" and
        -f "$AmrexDir/InstallDir/include/AMReX_Config.H") {
        if ($prevTarget ne $InstallDir) {
            system("touch $AmrexDir/InstallDir/include/AMReX_Config.H");
        }
        print "Linking FLEKS with the $label AMReX library $InstallDir\n";
    } else {
        print "AMReX ($InstallDir) is not installed yet; it will be compiled when you run 'make'.\n";
    }
}
################################################################################
sub print_help{

    print "
-s            Show the configuration for AMReX.

-debug        Compile with debug flags. Verbose GMRES residual logging is
              switched on: VERBOSE_GMRES = -DGMRES_VERBOSE in src/Makefile.
-nodebug      Do not use debug flags, and switch off the verbose GMRES
              residual logging (only the iteration count and the final
              residual are reported by the solver).

-simd[=ARCH]  Enable SIMD compiler flags (-march=native -fopenmp-simd by default,
              or -march=ARCH -fopenmp-simd if ARCH is given, e.g. x86-64-v3) in
              src/Makefile for C++ compilation. Enabled by default.
-nosimd       Disable extra SIMD compiler flags in src/Makefile.

-mi           Enable the self-contained magnetosphere-ionosphere (MI) coupling
              module (USE_MI_COUPLING = yes in src/Makefile, -D_MI_COUPLING_).
-nomi         Disable the MI coupling module (default).

-lev          Number of maximum grid levels. It is a uniform grid without AMR if lev=1.

-amrex2d      Link with the 2D AMReX library (AMReX_SPACEDIM = 2).
-amrex3d      Link with the 3D AMReX library (AMReX_SPACEDIM = 3). This is the default.
              AMReX is enabled automatically in the standalone FLEKS setup; by default the
              dimension of the currently-linked library is kept unless -amrex2d/-amrex3d is given.

-openmp       Build with OpenMP multithreading: enable OPENMPFLAG in Makefile.conf
              and link with an OpenMP build of AMReX in util/AMREX/InstallDir<N>D_omp
              (compiled on demand by 'make' with USE_OMP=TRUE).
-noopenmp     Disable OpenMP flags and link with the serial CPU build of AMReX.

-cuda[=ARCH]  Build for NVIDIA GPUs: link with a CUDA build of AMReX in
              util/AMREX/InstallDir<N>D_cuda, compiled on demand by 'make' for compute
              capability ARCH (default: auto-detected via nvidia-smi, or 80 if
              no GPU is present). The choice is kept by later Config.pl calls
              until -nocuda is given.
-nocuda       Link with the CPU build of AMReX.

-u            Show available user source options.

-u=NAME       Select user source file userfiles/NAMESource.h.

\n";
    exit -0;
}
