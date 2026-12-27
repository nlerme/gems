function GEMS_BuildLib(options)
%GEMS_BUILDLIB Compile GEMS_Mex for all four capacity types using C++14.
%   GEMS_BuildLib() builds an optimized MEX file next to this function.
%   GEMS_BuildLib(struct('Debug',true)) includes debugging information.
%   Input: optional scalar struct with one optional logical field Debug
%   (default false). No output. Run mex -setup C++ first in MATLAB.
%   Requires MATLAB R2018b or later, or GNU Octave with mkoctfile.
    if nargin == 0, options = struct(); end
    assert(isstruct(options) && isscalar(options) && ...
           all(ismember(fieldnames(options),{'Debug'})), 'Expected a struct with optional Debug');
    if isfield(options,'Debug')
        validateattributes(options.Debug,{'logical'},{'scalar'});
    end
    debug = isfield(options,'Debug') && options.Debug;
    here = fileparts(mfilename('fullpath'));
    before = cd(here);
    cleanup = onCleanup(@() cd(before)); %#ok<NASGU>
    clear GEMS_Mex
    inc = ['-I' fullfile(here,'..','include')];
    if exist('OCTAVE_VERSION','builtin')
        old = getenv('CXXFLAGS');
        restore = onCleanup(@() setenv('CXXFLAGS',old)); %#ok<NASGU>
        level = '-O2';
        if debug, level = '-O0 -g'; end
        setenv('CXXFLAGS',[old ' -std=c++14 -pthread -fPIC ' level]);
        mkoctfile('--mex',inc,'GEMS_Mex.cpp','-o','GEMS_Mex');
    else
        assert(~verLessThan('matlab','9.5'),'GEMS requires MATLAB R2018b or later.');
        compiler = mex.getCompilerConfigurations('C++','Selected');
        assert(~isempty(compiler),'Configure a C++14 compiler with mex -setup C++.');
        % -R2018a selects the interleaved C Matrix API, also used in R2018b.
        flags = {'-R2018a',inc};
        if debug
            flags{end+1} = '-g';
        else
            flags{end+1} = '-O';
        end
        if ispc && strcmpi(compiler.Manufacturer,'Microsoft')
            flags{end+1} = 'COMPFLAGS=$COMPFLAGS /std:c++14 /EHsc /bigobj';
        elseif ispc
            flags{end+1} = 'CXXFLAGS=$CXXFLAGS -std=c++14';
        else
            flags{end+1} = 'CXXFLAGS=$CXXFLAGS -std=c++14 -pthread';
            flags{end+1} = 'LDFLAGS=$LDFLAGS -pthread';
        end
        mex(flags{:},'GEMS_Mex.cpp','-output','GEMS_Mex');
    end
    rehash
end
