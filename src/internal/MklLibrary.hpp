/**
 * @file MklLibrary.hpp
 * @brief The functions of Intel oneMKL that CFVTool uses. They are loaded when the program runs.
 *
 * Therefore the library is built without oneMKL, and the same program works with and without it. The
 * types below are those of the headers of oneMKL with 32-bit integers ("LP64").
 */

#ifndef CFVTOOL_INTERNAL_MKL_LIBRARY_H
#define CFVTOOL_INTERNAL_MKL_LIBRARY_H

namespace CFVTool
{
    namespace internal
    {

        struct Mkl
        {
            using Int = int;
            using Sparse = struct SparseMatrixHandle *;

            static constexpr int success = 0;
            static constexpr int indexBaseOne = 1;
            static constexpr int nonTranspose = 10;
            static constexpr int general = 20, triangular = 23;
            static constexpr int lower = 40, upper = 41;
            static constexpr int nonUnit = 50, unit = 51;

            /** @brief `matrix_descr` of oneMKL. */
            struct Description
            {
                int type = general;
                int mode = 0;
                int diagonal = 0;
            };

            int (*getMaxThreads)();
            void (*setNumThreads)(int);

            void (*pardiso)(void **handle, const Int *maxfct, const Int *mnum, const Int *type, const Int *phase,
                            const Int *n, const void *a, const Int *ia, const Int *ja, Int *perm, const Int *nrhs,
                            Int *iparm, const Int *messages, void *b, void *x, Int *error);

            void (*dfgmresInit)(const Int *n, const double *x, const double *b, Int *request, Int *ipar, double *dpar,
                                double *work);
            void (*dfgmresCheck)(const Int *n, const double *x, const double *b, Int *request, Int *ipar, double *dpar,
                                 double *work);
            void (*dfgmres)(const Int *n, double *x, double *b, Int *request, Int *ipar, double *dpar, double *work);
            void (*dfgmresGet)(const Int *n, double *x, double *b, Int *request, const Int *ipar, const double *dpar,
                               double *work, Int *iterations);
            void (*dcsrilut)(const Int *n, const double *a, const Int *ia, const Int *ja, double *lu, Int *luStart,
                             Int *luColumns, const double *tolerance, const Int *fill, const Int *ipar,
                             const double *dpar, Int *error);

            int (*createCsr)(Sparse *matrix, int indexBase, Int rows, Int columns, Int *rowStart, Int *rowEnd,
                             Int *columnIndex, double *values);
            int (*destroy)(Sparse matrix);
            int (*setMvHint)(Sparse matrix, int operation, Description description, Int calls);
            int (*setSvHint)(Sparse matrix, int operation, Description description, Int calls);
            int (*optimize)(Sparse matrix);
            int (*mv)(int operation, double alpha, Sparse matrix, Description description, const double *x, double beta,
                      double *y);
            int (*trsv)(int operation, double alpha, Sparse matrix, Description description, const double *x, double *y);
        };

        /**
         * @brief oneMKL, or `nullptr` if this computer does not have it.
         *
         * The first call searches and loads it, which can take a second. See `hasMKL` for the folders.
         */
        const Mkl *mkl();

    } // namespace internal
} // namespace CFVTool

#endif // CFVTOOL_INTERNAL_MKL_LIBRARY_H
