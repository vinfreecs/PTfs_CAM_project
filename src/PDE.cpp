#include "PDE.h"
#include <math.h>
#include <iostream>
#include <omp.h>
#ifdef LIKWID_PERFMON
    #include <likwid.h>
#endif
//default boundary function as in ex01
double defaultBoundary(int i, int j, double h_x, double h_y)
{
    return sin(M_PI*i*h_x)*sinh(M_PI*j*h_y);
}
//default rhs function as in ex01
double zeroFunc(int i, int j, double h_x, double h_y)
{
    return 0 + 0*i*h_x + 0*j*h_y;
}

//Constructor
PDE::PDE(int len_x_, int len_y_, int grids_x_, int grids_y_):len_x(len_x_), len_y(len_y_), grids_x(grids_x_+2*HALO), grids_y(grids_y_+2*HALO)
{
    h_x = static_cast<double>(len_x)/(grids_x-1.0);
    h_y = static_cast<double>(len_y)/(grids_y-1.0);

    initFunc = zeroFunc;

    //by default all boundary is Dirichlet
    for (int i=0; i<4; ++i){
        boundary[i] = Dirichlet;
        boundaryFunc[i] = zeroFunc;
    }
}

int PDE::numGrids_x(bool halo)
{
    int halo_x = halo ? 0:2*HALO;
    return (grids_x-halo_x);
}

int PDE::numGrids_y(bool halo)
{
    int halo_y = halo ? 0:2*HALO;
    return (grids_y-halo_y);
}


void PDE::init(Grid *grid)
{
#ifdef DEBUG
    assert((grid->numGrids_y(true)==grids_y) && (grid->numGrids_x(true)==grids_x));
#endif
    grid->fill(std::bind(initFunc,std::placeholders::_1,std::placeholders::_2,h_x,h_y));
}

// Boundary Condition
void PDE::applyBoundary(Grid *u)
{
#ifdef DEBUG
    assert((u->numGrids_y(true)==grids_y) && (u->numGrids_x(true)==grids_x));
#endif
    if(boundary[NORTH]==Dirichlet){
        u->fillBoundary(std::bind(boundaryFunc[NORTH],std::placeholders::_1,std::placeholders::_2,h_x,h_y),NORTH);
    }
    if(boundary[SOUTH]==Dirichlet){
        u->fillBoundary(std::bind(boundaryFunc[SOUTH],std::placeholders::_1,std::placeholders::_2,h_x,h_y),SOUTH);
    }
    if(boundary[EAST]==Dirichlet){
        u->fillBoundary(std::bind(boundaryFunc[EAST],std::placeholders::_1,std::placeholders::_2,h_x,h_y),EAST);
    }
    if(boundary[WEST]==Dirichlet){
        u->fillBoundary(std::bind(boundaryFunc[WEST],std::placeholders::_1,std::placeholders::_2,h_x,h_y),WEST);
    }
}

//It refreshes Neumann boundary, 2 nd argument is to allow for refreshing with 0 shifts, ie in coarser levels
void PDE::refreshBoundary(Grid *u)
{
#ifdef DEBUG
    assert((u->numGrids_y(true)==grids_y) && (u->numGrids_x(true)==grids_x));
#endif
    if(boundary[NORTH]==Neumann){
        u->copyToHalo(std::bind(boundaryFunc[NORTH],std::placeholders::_1,std::placeholders::_2,h_x,h_y),NORTH);
    }
    if(boundary[SOUTH]==Neumann){
        u->copyToHalo(std::bind(boundaryFunc[SOUTH],std::placeholders::_1,std::placeholders::_2,h_x,h_y),SOUTH);
    }
    if(boundary[EAST]==Neumann){
        u->copyToHalo(std::bind(boundaryFunc[EAST],std::placeholders::_1,std::placeholders::_2,h_x,h_y),EAST);
    }
    if(boundary[WEST]==Neumann){
        u->copyToHalo(std::bind(boundaryFunc[WEST],std::placeholders::_1,std::placeholders::_2,h_x,h_y),WEST);
    }
}

double PDE::apply_dot_stencil(Grid* lhs, Grid* x, double alpha_0)
{
    START_TIMER(APPLY_DOT_STENCIL);

#ifdef DEBUG
    assert((lhs->numGrids_y(true)==grids_y) && (lhs->numGrids_x(true)==grids_x));
    assert((x->numGrids_y(true)==grids_y) && (x->numGrids_x(true)==grids_x));
#endif

    const int xSize = numGrids_x(true);
    const int ySize = numGrids_y(true);

    const double w_x = 1.0/(h_x*h_x);
    const double w_y = 1.0/(h_y*h_y);
    const double w_c = 2.0*w_x + 2.0*w_y;

    double dot_res = 0.0;

    const int BS = 128;
    #pragma omp parallel
    {
        #ifdef LIKWID_PERFMON
        LIKWID_MARKER_START("APPLY_DOT_STENCIL");
        #endif

        // collapse(2) distributes 2D loops, reduction accumulates dot_res
       
        if(xSize>100000){
            // for (int jj = 1; jj < ySize-1; jj += BS) {
            //     #pragma omp for reduction(+:dot_res) schedule(static)
            //     for (int ii = 1; ii < xSize-1; ii += BS) {
            //         int jmax = std::min(jj+BS, ySize-1);
            //         int imax = std::min(ii+BS, xSize-1);
            //         for (int j = jj; j < jmax; ++j) {
            //             #pragma omp simd reduction(+:dot_res)
            //             for (int i = ii; i < imax; ++i) {
            //                 double val = w_c*(*x)(j,i)
            //                         - w_y*((*x)(j+1,i) + (*x)(j-1,i))
            //                         - w_x*((*x)(j,i+1) + (*x)(j,i-1));
            //                 (*lhs)(j,i) = val;
            //                 dot_res += val * (*x)(j,i);
            //             }
            //         }
            //     }
            // }
            #pragma omp for collapse(2) reduction(+:dot_res) schedule(static)
            for (int jj = 1; jj < ySize-1; jj += BS) {
                for (int ii = 1; ii < xSize-1; ii += BS) {
                    int jmax = std::min(jj+BS, ySize-1);
                    int imax = std::min(ii+BS, xSize-1);
                    for (int j = jj; j < jmax; ++j) {
                        #pragma omp simd reduction(+:dot_res)
                        for (int i = ii; i < imax; ++i) {
                            double val = w_c*(*x)(j,i)
                                    - w_y*((*x)(j+1,i) + (*x)(j-1,i))
                                    - w_x*((*x)(j,i+1) + (*x)(j,i-1));
                            (*lhs)(j,i) = val;
                            dot_res += val * (*x)(j,i);
                        }
                    }
                }
            }
        }


    else{
        #pragma omp for reduction(+:dot_res) schedule(static)
        for (int j = 1; j < ySize-1; ++j)
        {
            #pragma omp simd reduction(+:dot_res)
            for (int i = 1; i < xSize-1; ++i)
            {
                double val = w_c*(*x)(j,i) 
                        - w_y*((*x)(j+1,i) + (*x)(j-1,i)) 
                        - w_x*((*x)(j,i+1) + (*x)(j,i-1));
                
                (*lhs)(j,i) = val;   // applyStencil part
                dot_res += val * (*x)(j,i); // dotProduct part
            }
        }
    }


        #ifdef LIKWID_PERFMON
        LIKWID_MARKER_STOP("APPLY_DOT_STENCIL");
        #endif
    }

    STOP_TIMER(APPLY_DOT_STENCIL);

    return alpha_0 / dot_res;
}



//Applies stencil operation on to x
//i.e., lhs = A*x

void PDE::applyStencil(Grid* lhs, Grid* x)
{
    START_TIMER(APPLY_STENCIL);

#ifdef DEBUG
    assert((lhs->numGrids_y(true)==grids_y) && (lhs->numGrids_x(true)==grids_x));
    assert((x->numGrids_y(true)==grids_y) && (x->numGrids_x(true)==grids_x));
#endif
    const int xSize = numGrids_x(true);
    const int ySize = numGrids_y(true);

    const double w_x = 1.0/(h_x*h_x);
    const double w_y = 1.0/(h_y*h_y);
    const double w_c = 2.0*w_x + 2.0*w_y;


    #pragma omp parallel
    {
        #ifdef LIKWID_PERFMON
            LIKWID_MARKER_START("APPLY_STENCIL");
        #endif
        #pragma omp for collapse(2) schedule(static)
        for ( int j=1; j<ySize-1; ++j)
        {
            for ( int i=1; i<xSize-1; ++i)
            {
                (*lhs)(j,i) = w_c*(*x)(j,i) - w_y*((*x)(j+1,i) + (*x)(j-1,i)) - w_x*((*x)(j,i+1) + (*x)(j,i-1));
            }
        }
        #ifdef LIKWID_PERFMON
            LIKWID_MARKER_STOP("APPLY_STENCIL");
        #endif
    }
    STOP_TIMER(APPLY_STENCIL);
}

//GS preconditioning; solving for x: A*x=rhs
double PDE::GSPreCon(Grid* rhs, Grid *x)
{
    START_TIMER(GS_PRE_CON);

#ifdef DEBUG
    assert((rhs->numGrids_y(true) == grids_y) && (rhs->numGrids_x(true) == grids_x));
    assert((x->numGrids_y(true) == grids_y) && (x->numGrids_x(true) == grids_x));
#endif
    const int xSize = x->numGrids_x(true);
    const int ySize = x->numGrids_y(true);

    const double w_x = 1.0 / (h_x * h_x);
    const double w_y = 1.0 / (h_y * h_y);
    const double w_c = 1.0 / static_cast<double>((2.0 * w_x + 2.0 * w_y));

    double dot_res = 0;  // Initialize dot product result

    if (xSize > ySize) {
        #pragma omp parallel
        {
            #ifdef LIKWID_PERFMON
                LIKWID_MARKER_START("GS_PRE_CON");
            #endif

            int nthreads = omp_get_num_threads();
            int th_id = omp_get_thread_num();
            int istart = (((xSize - 2) / nthreads) * th_id + 1);
            int iend = (th_id == (nthreads - 1)) ? (xSize - 2) : (((xSize - 2) / nthreads) * (th_id + 1));

            // Forward substitution
            for (int jj = 1; jj <= (ySize - 2 + nthreads - 1); ++jj) {
                int j = jj - th_id;
                if ((j >= 1) && (j <= ySize - 2)) {
                    for (int i = istart; i <= iend; ++i) {
                        (*x)(j, i) = w_c * ((*rhs)(j, i) + w_y * (*x)(j - 1, i) + w_x * (*x)(j, i - 1));
                    }
                }
                #pragma omp barrier
            }

            #pragma omp barrier

            // Backward substitution
            for (int jj = (ySize - 2 + nthreads - 1); jj >= 1; --jj) {
                int j = jj - th_id;
                if ((j >= 1) && (j <= ySize - 2)) {
                    for (int i = iend; i >= istart; --i) {
                        (*x)(j, i) = (*x)(j, i) + w_c * (w_y * (*x)(j + 1, i) + w_x * (*x)(j, i + 1));
                    }
                }
                #pragma omp barrier
            }

            #ifdef LIKWID_PERFMON
                LIKWID_MARKER_STOP("GS_PRE_CON");
            #endif
        }
    } else {
        #pragma omp parallel
        {
            #ifdef LIKWID_PERFMON
                LIKWID_MARKER_START("GS_PRE_CON");
            #endif

            int nthreads = omp_get_num_threads();
            int th_id = omp_get_thread_num();
            int jstart = (((ySize - 2) / nthreads) * th_id + 1);
            int jend = (th_id == (nthreads - 1)) ? (ySize - 2) : (((ySize - 2) / nthreads) * (th_id + 1));

            // Forward substitution
            for (int ii = 1; ii <= (xSize - 2 + nthreads - 1); ++ii) {
                int i = ii - th_id;  // Change indexing to iterate over columns
                if ((i >= 1) && (i <= xSize - 2)) {
                    for (int j = jstart; j <= jend; ++j)  // Iterate over rows
                    {
                        (*x)(j, i) = w_c * ((*rhs)(j, i) + w_y * (*x)(j - 1, i) + w_x * (*x)(j, i - 1));
                    }
                }
                #pragma omp barrier
            }

            #pragma omp barrier

            // Backward substitution
            for (int ii = (xSize - 2 + nthreads - 1); ii >= 1; --ii) {
                int i = ii - th_id;  // Change indexing to iterate over columns
                if ((i >= 1) && (i <= xSize - 2)) {
                    for (int j = jend; j >= jstart; --j)  // Iterate over rows
                    {
                        (*x)(j, i) = (*x)(j, i) + w_c * (w_y * (*x)(j + 1, i) + w_x * (*x)(j, i + 1));
                    }
                }
                #pragma omp barrier
            }

            #ifdef LIKWID_PERFMON
                LIKWID_MARKER_STOP("GS_PRE_CON");
            #endif
        }
    }

    // Calculate dot product within GSPreCon
    int shift = HALO;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:dot_res)
    for (int yIndex = shift; yIndex < x->numGrids_y(true) - shift; ++yIndex) {
        for (int xIndex = shift; xIndex < x->numGrids_x(true) - shift; ++xIndex) {
            dot_res += (*x)(yIndex, xIndex) * (*rhs)(yIndex, xIndex);
        }
    }

    STOP_TIMER(GS_PRE_CON);

    // Now return the dot product result
    return dot_res;
}



int PDE::solve(Grid *x, Grid *b, Solver type, int niter, double tol)
{
    SolverClass solver(this, x, b);
    if(type==CG)
    {
        return solver.CG(niter, tol);
    }
    else if(type==PCG)
    {
        return solver.PCG(niter, tol);
    }
    else
    {
        printf("Solver not existing\n");
        return -1;
    }
}

// double PDE::GSPreCon(Grid* rhs, Grid *x)
// {
//     START_TIMER(GS_PRE_CON);

// #ifdef DEBUG
//     assert((rhs->numGrids_y(true) == grids_y) && (rhs->numGrids_x(true) == grids_x));
//     assert((x->numGrids_y(true) == grids_y) && (x->numGrids_x(true) == grids_x));
// #endif
//     const int xSize = x->numGrids_x(true);
//     const int ySize = x->numGrids_y(true);

//     const double w_x = 1.0 / (h_x * h_x);
//     const double w_y = 1.0 / (h_y * h_y);
//     const double w_c = 1.0 / static_cast<double>((2.0 * w_x + 2.0 * w_y));

//     double dot_res = 0.0;

//     // ----------------------------
//     // Unified wavefront GS
//     // ----------------------------
//     #pragma omp parallel
//     {
//         #ifdef LIKWID_PERFMON
//         LIKWID_MARKER_START("GS_PRE_CON");
//         #endif

//         int nthreads = omp_get_num_threads();
//         int th_id    = omp_get_thread_num();

//         // Partition depends on aspect ratio
//         int istart, iend, jstart, jend;
//         bool splitX = (xSize > ySize);

//         if (splitX) {
//             istart = (((xSize - 2) / nthreads) * th_id + 1);
//             iend   = (th_id == (nthreads - 1)) ? (xSize - 2)
//                                                : (((xSize - 2) / nthreads) * (th_id + 1));
//             jstart = 1;
//             jend   = ySize - 2;
//         } else {
//             jstart = (((ySize - 2) / nthreads) * th_id + 1);
//             jend   = (th_id == (nthreads - 1)) ? (ySize - 2)
//                                                : (((ySize - 2) / nthreads) * (th_id + 1));
//             istart = 1;
//             iend   = xSize - 2;
//         }

//         // ---------------- Forward substitution ----------------
//         int waveMax = (splitX ? (ySize - 2 + nthreads - 1)
//                               : (xSize - 2 + nthreads - 1));
//         for (int step = 1; step <= waveMax; ++step) {
//             if (splitX) {
//                 int j = step - th_id;
//                 if (j >= 1 && j <= ySize - 2) {
//                     for (int i = istart; i <= iend; ++i) {
//                         (*x)(j,i) = w_c * ((*rhs)(j,i)
//                                          + w_y * (*x)(j-1,i)
//                                          + w_x * (*x)(j, i-1));
//                     }
//                 }
//             } else {
//                 int i = step - th_id;
//                 if (i >= 1 && i <= xSize - 2) {
//                     for (int j = jstart; j <= jend; ++j) {
//                         (*x)(j,i) = w_c * ((*rhs)(j,i)
//                                          + w_y * (*x)(j-1,i)
//                                          + w_x * (*x)(j, i-1));
//                     }
//                 }
//             }
//             #pragma omp barrier
//         }

//         #pragma omp barrier

//         // ---------------- Backward substitution ----------------
//         for (int step = waveMax; step >= 1; --step) {
//             if (splitX) {
//                 int j = step - th_id;
//                 if (j >= 1 && j <= ySize - 2) {
//                     for (int i = iend; i >= istart; --i) {
//                         (*x)(j,i) = (*x)(j,i)
//                                   + w_c * ( w_y * (*x)(j+1,i)
//                                           + w_x * (*x)(j, i+1));
//                     }
//                 }
//             } else {
//                 int i = step - th_id;
//                 if (i >= 1 && i <= xSize - 2) {
//                     for (int j = jend; j >= jstart; --j) {
//                         (*x)(j,i) = (*x)(j,i)
//                                   + w_c * ( w_y * (*x)(j+1,i)
//                                           + w_x * (*x)(j, i+1));
//                     }
//                 }
//             }
//             #pragma omp barrier
//         }

//         #ifdef LIKWID_PERFMON
//         LIKWID_MARKER_STOP("GS_PRE_CON");
//         #endif
//     }

//     // ---------------- Dot product (parallel) ----------------
//     int shift = HALO;
//     #pragma omp parallel for collapse(2) schedule(static) reduction(+:dot_res)
//     for (int j = shift; j < ySize - shift; ++j) {
//         for (int i = shift; i < xSize - shift; ++i) {
//             dot_res += (*x)(j,i) * (*rhs)(j,i);
//         }
//     }

//     STOP_TIMER(GS_PRE_CON);
//     return dot_res;
// }
