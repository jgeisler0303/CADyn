function makeCADynMex(model_name, target_path, mex_cpp, mex_name, add_includes)
%% TODO replace with makeMex

if ~exist('mex_cpp', 'var') || isempty(mex_cpp)
    mex_cpp= 'CADyn_mex.cpp';
end

cagem_path= getenv('cagem_path');
if isempty(cagem_path)
    error('Please set path to cagem.mac script via "setenv(''cagem_path'', ''PATH_TO_CAMGEM.MAC'');');
end

cagem_base= fileparts(cagem_path);
cagem_base= fileparts(cagem_base);

start_dir= pwd;
cleanupObj = onCleanup(@()cd(start_dir));

cd(target_path);

if ~exist('mex_name', 'var') || isempty(mex_name)
    mex_name= [model_name '_mex'];
end


v= ver;
is_matlab= ~strcmp(v(1).Name, 'Octave');
if is_matlab
    [~, mex_function]= fileparts(mex_name);
    clear(mex_function) % not "clear mex": this would unload the acados solvers in use and crash MATLAB
    output_str= '-output';
else
    clear(mex_name);
    output_str= '-o';
end

if isempty(fileparts(mex_cpp))
    mex_file= fullfile(cagem_base, 'src', mex_cpp);
else
    mex_file= mex_cpp;
end

defines= {['MBSystem=' model_name]};
if ispc
    defines{end+1}= '_USE_MATH_DEFINES';
end
%  if exist('sfun', 'var') && sfun
%      defines{end+1}= ['S_FUNCTION_NAME=' mex_name];
%  end

defines= strcat('-D', defines);

options= {'-g' output_str mex_name};
if is_matlab
    options= [options {'CXXFLAGS="$CXXFLAGS -std=c++17 -Wall -fdiagnostics-show-option"'}];
end
    
includes= {
    '.', ...
    fullfile(cagem_base, 'src'), ...
    };
if ~isempty(getenv('EIGEN3'))
    includes{end+1} = getenv('EIGEN3');
end

if exist('add_includes', 'var')
    if ~iscell(add_includes)
        add_includes= {add_includes};
    end
    includes= [includes add_includes];
end
includes= strcat('-I', includes);

sources= {};

mex_name_ext= [mex_name '.' mexext];
if exist(fullfile(start_dir, mex_name_ext), 'file')
    delete(fullfile(start_dir, mex_name_ext));
end

if ~is_matlab
    old_cxxflags= getenv('CXXFLAGS');
    [~, cxxflags]= system('mkoctfile --print  CXXFLAGS');
    cxxflags= [cxxflags ' -std=c++17 -Wall -fdiagnostics-show-option '];
    cxxflags= strrep(cxxflags, newline, ' ');
    setenv('CXXFLAGS', cxxflags);
end

mex(options{:}, defines{:}, includes{:}, mex_file, sources{:}); %, lib_dirs{:}, libs{:})

if ~is_matlab
    setenv('CXXFLAGS', old_cxxflags);
end

compiled= false;
code_file= [model_name '_direct.hpp'];
if exist(mex_name_ext, 'file') && exist(code_file, 'file')
    dd_src= dir(code_file);
    dd_dst= dir(mex_name_ext);
    if dd_src.datenum<dd_dst.datenum
        compiled= true;
    end
end
if ~compiled
    error('Mex was not properly compiled');
end
