/**
 * @file MklLibrary.cpp
 * @brief Searches Intel oneMKL and loads it while the program runs.
 *
 * Only `mkl_rt` is loaded here. This library of oneMKL then loads the parts for the processor.
 */

#include "internal/MklLibrary.hpp"
#include "solvers/SolverOptions.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <mutex>
#include <string>
#include <system_error>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace CFVTool
{
    namespace
    {
        namespace fs = std::filesystem;

        std::mutex mutex;
        bool searched = false;
        bool found = false;
        internal::Mkl functions;
        std::string chosenFolder; ///< from setMKLFolder, in UTF-8

        using Library = void *;
        using Folders = std::vector<fs::path>;

#ifdef _WIN32
        constexpr wchar_t pathSeparator = L';';

        /** @brief Value of an environment variable; empty if it is not set. */
        std::wstring environment(const std::string &name)
        {
            const std::wstring wideName(name.begin(), name.end());
            const DWORD size = GetEnvironmentVariableW(wideName.c_str(), nullptr, 0);
            std::wstring value(size, L'\0');
            value.resize(size > 0 ? GetEnvironmentVariableW(wideName.c_str(), &value[0], size) : 0);
            return value;
        }

        const char *const searchPath = "PATH";

        std::string fileName(int version) { return "mkl_rt." + std::to_string(version) + ".dll"; }

        Library open(const fs::path &file)
        {
            return reinterpret_cast<Library>(LoadLibraryExW(file.c_str(), nullptr, LOAD_WITH_ALTERED_SEARCH_PATH));
        }

        void close(Library library) { FreeLibrary(reinterpret_cast<HMODULE>(library)); }

        void *symbol(Library library, const char *name)
        {
            return reinterpret_cast<void *>(GetProcAddress(reinterpret_cast<HMODULE>(library), name));
        }

        const char *const openMpFile = "libiomp5md.dll";
        bool openMpIsLoaded() { return GetModuleHandleW(L"libiomp5md.dll") != nullptr; }

        /** @brief oneMKL searches its other DLLs only in the PATH. This changes the PATH of this program only. */
        void prepareFolder(const fs::path &folder)
        {
            SetEnvironmentVariableW(L"PATH", (folder.wstring() + pathSeparator + environment(searchPath)).c_str());
        }

        /** @brief Folders of the installer of Intel. */
        void addStandardFolders(Folders &folders)
        {
            for (const auto &programs : {environment("ProgramFiles(x86)"), environment("ProgramFiles")})
            {
                if (!programs.empty())
                    folders.push_back(fs::path(programs) / "Intel" / "oneAPI" / "mkl" / "latest" / "bin");
            }
        }
#else
        constexpr char pathSeparator = ':';

        std::string environment(const std::string &name)
        {
            const char *value = std::getenv(name.c_str());
            return value ? value : "";
        }

        const char *const searchPath = "LD_LIBRARY_PATH";

        /** @brief Before 2021, and in the packages of Ubuntu and Debian, the name has no version. */
        std::string fileName(int version) { return "libmkl_rt.so" + (version > 1 ? "." + std::to_string(version) : ""); }

        // The other parts of oneMKL use functions of mkl_rt, so these must be visible to them (RTLD_GLOBAL).
        Library open(const fs::path &file) { return dlopen(file.c_str(), RTLD_LAZY | RTLD_GLOBAL); }

        void close(Library library) { dlclose(library); }

        void *symbol(Library library, const char *name) { return dlsym(library, name); }

        const char *const openMpFile = "libiomp5.so";
        bool openMpIsLoaded() { return dlopen(openMpFile, RTLD_LAZY | RTLD_NOLOAD) != nullptr; }

        void prepareFolder(const fs::path &) {}

        void addStandardFolders(Folders &folders)
        {
            folders.push_back("/opt/intel/oneapi/mkl/latest/lib");
            folders.push_back("/usr/lib/x86_64-linux-gnu"); // package libmkl-rt of Ubuntu and Debian
        }
#endif

        template <typename Function>
        bool get(Library library, const char *name, Function &function)
        {
            function = reinterpret_cast<Function>(symbol(library, name));
            return function != nullptr;
        }

        bool getFunctions(Library library, internal::Mkl &m)
        {
            return get(library, "MKL_Get_Max_Threads", m.getMaxThreads) &&
                   get(library, "MKL_Set_Num_Threads", m.setNumThreads) && get(library, "pardiso", m.pardiso) &&
                   get(library, "dfgmres_init", m.dfgmresInit) && get(library, "dfgmres_check", m.dfgmresCheck) &&
                   get(library, "dfgmres", m.dfgmres) && get(library, "dfgmres_get", m.dfgmresGet) &&
                   get(library, "dcsrilut", m.dcsrilut) && get(library, "mkl_sparse_d_create_csr", m.createCsr) &&
                   get(library, "mkl_sparse_destroy", m.destroy) &&
                   get(library, "mkl_sparse_set_mv_hint", m.setMvHint) &&
                   get(library, "mkl_sparse_set_sv_hint", m.setSvHint) &&
                   get(library, "mkl_sparse_optimize", m.optimize) && get(library, "mkl_sparse_d_mv", m.mv) &&
                   get(library, "mkl_sparse_d_trsv", m.trsv);
        }

        bool isFile(const fs::path &path)
        {
            std::error_code error;
            return fs::is_regular_file(path, error);
        }

        /** @brief The OpenMP library of Intel, which oneMKL needs. Two copies in one program would stop it. */
        void loadOpenMp(const fs::path &folder)
        {
            if (openMpIsLoaded())
                return;
            const fs::path compiler = folder / ".." / ".." / ".." / "compiler" / "latest";
            for (const fs::path &place : {folder, compiler / "bin", compiler / "lib"})
            {
                if (isFile(place / openMpFile))
                {
                    prepareFolder(place);
                    open(place / openMpFile);
                    return;
                }
            }
        }

        Folders foldersToSearch(const fs::path &requested)
        {
            Folders folders;
            if (!requested.empty())
                folders.push_back(requested);
            if (!chosenFolder.empty())
                folders.push_back(fs::u8path(chosenFolder));
            const auto root = environment("MKLROOT");
            if (!root.empty())
            {
                folders.push_back(fs::path(root) / "bin");
                folders.push_back(fs::path(root) / "lib");
            }
            const auto path = environment(searchPath);
            for (std::size_t start = 0; start < path.size();)
            {
                const std::size_t end = std::min(path.find(pathSeparator, start), path.size());
                const fs::path folder = path.substr(start, end - start);
                // A relative folder would depend on where the program is started.
                if (folder.is_absolute())
                    folders.push_back(folder);
                start = end + 1;
            }
            addStandardFolders(folders);
            return folders;
        }

        bool load(internal::Mkl &m)
        {
#ifdef CFVTOOL_ENABLE_MKL
            const fs::path requested = environment("CFVTOOL_MKL");
            if (requested == "off" || requested == "OFF" || requested == "0")
                return false;
            for (const fs::path &folder : foldersToSearch(requested))
            {
                for (int version = 9; version >= 1; --version)
                {
                    const fs::path file = folder / fileName(version);
                    if (!isFile(file))
                        continue;
                    loadOpenMp(folder);
                    prepareFolder(folder);
                    if (Library library = open(file))
                    {
                        if (getFunctions(library, m))
                            return true;
                        close(library);
                    }
                }
            }
#else
            (void)m;
#endif
            return false;
        }

    } // namespace

    const internal::Mkl *internal::mkl()
    {
        const std::lock_guard<std::mutex> lock(mutex);
        if (!searched)
        {
            found = load(functions);
            searched = true;
        }
        return found ? &functions : nullptr;
    }

    bool hasMKL()
    {
        return internal::mkl() != nullptr;
    }

    void setMKLFolder(const std::string &folder)
    {
        const std::lock_guard<std::mutex> lock(mutex);
        chosenFolder = folder;
        searched = found; // search again, unless oneMKL is already in use
    }

} // namespace CFVTool
