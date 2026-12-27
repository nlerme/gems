function GEMS_BuildLib(options)
%GEMS_BUILDLIB Compile all four capacity types with the configured C++ compiler.
%   GEMS_BuildLib(struct('Debug',true)) enables debug symbols.
    if nargin == 0, options = struct(); end
    debug = isfield(options,'Debug') && options.Debug;
    here = fileparts(mfilename('fullpath'));
    before = cd(here);
    cleanup = onCleanup(@() cd(before)); %#ok<NASGU>
    clear gems_mex
    inc = ['-I' fullfile(here,'..','include')];
    if exist('OCTAVE_VERSION','builtin')
        old = getenv('CXXFLAGS');
        restore = onCleanup(@() setenv('CXXFLAGS',old)); %#ok<NASGU>
        level = '-O2';
        if debug, level = '-O0 -g'; end
        setenv('CXXFLAGS',[old ' -std=c++17 -pthread -fPIC ' level]);
        mkoctfile('--mex',inc,'gems_mex.cpp','-o','gems_mex');
    else
        flags = {'-R2018a',inc};
        if debug
            flags{end+1} = '-g';
        else
            flags{end+1} = '-O';
        end
        if ispc
            flags{end+1} = 'COMPFLAGS=$COMPFLAGS /std:c++17 /EHsc';
        else
            flags{end+1} = 'CXXFLAGS=$CXXFLAGS -std=c++17 -pthread';
            flags{end+1} = 'LDFLAGS=$LDFLAGS -pthread';
        end
        mex(flags{:},'gems_mex.cpp','-output','gems_mex');
    end
    rehash
end
