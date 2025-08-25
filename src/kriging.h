#ifndef KRIGING_H
#define KRIGING_H

#ifdef __cplusplus
extern "C"
{
#endif // __cplusplus

#ifdef KRIGING_EXPORTS
#define KRIGING_API __declspec(dllexport)
#else
#define KRIGING_API __declspec(dllimport)
#endif

/// default max point count from kriging.
#define KRIGING_DEFAULT_MAX_POINT_COUNT 5000

/// default use memory max percent.
#define USE_AVAILABLE_PHYSICAL_MEMORY_MAX_PERCENT 0.8

/// success
#define IDW_OR_KRIGING_NEW_SUCCESS 0x0000

/// strict is true, but r <= 0
#define IDW_OR_KRIGING_NEW_ERROR001 0x0001

/// points is NULL or point_count is 0
#define IDW_OR_KRIGING_NEW_ERROR002 0x0002

/// points too much, point_count > max_point_count
#define KRIGING_NEW_ERROR003 0x0003

/// attempt call *_new function in an same instance more then once, 
/// it leads to memory leaks.
#define IDW_OR_KRIGING_NEW_ERROR004 0x0004
#define IDW_DEFAULT_E 1e-8

    typedef struct kriging
    {
        double *semi;
        double *points;
        double result[3];
        double a;
        double c0pc;
        double r;
        size_t point_count;
        size_t semi_count;
        unsigned char strict;
        unsigned char use_linear;
    } kriging;

    /// @brief construct kriging structure
    /// @param self pointer to a kriging instance
    /// @param points points array likes [p1x, p1y, p1z, p2x, p2y, p2z ...]
    /// @param point_count number of points (array size / 3)
    /// @param r search range
    /// @param strict if != 0, the output z value will be NAN when distance < r
    /// @param max_point_count default value is KRIGING_DEFAULT_MAX_POINT_COUNT
    /// @return error code, KRIGING_NEW_*
    KRIGING_API int kriging_new(kriging *self, const double *points, size_t point_count, double r, unsigned char strict, size_t max_point_count);
    
    /// @brief free idw kriging
    /// @param self pointer to a kriging instance
    KRIGING_API void kriging_delete(kriging *self);

    typedef struct IDW
    {
        double *points;
        double alpha;
        double r;
        double e;
        size_t point_count;
        unsigned char strict;
    } IDW;

    /// @brief construct idw structure
    /// @param self pointer to a idw instance
    /// @param points points array likes [p1x, p1y, p1z, p2x, p2y, p2z ...]
    /// @param point_count number of points (array size / 3)
    /// @param alpha alpha for idw
    /// @param r search range
    /// @param e epsilon, default value is IDW_DEFAULT_E
    /// @param strict if != 0, the output z value will be NAN when distance < r
    /// @return error code, IDW_NEW_*
    KRIGING_API int IDW_new(IDW *self, const double *points, size_t point_count, double alpha, double r, double e, unsigned char strict);

    /// @brief free idw structure
    /// @param self pointer to a idw instance
    KRIGING_API void IDW_delete(IDW *self);

    /// @brief generate grid z value
    /// @param self pointer to a idw instance
    /// @param grids [IN x and y, OUT z]
    /// @param grid_count number of grid points (array size / 3)
    /// @param max_percent limited memory, default is USE_AVAILABLE_PHYSICAL_MEMORY_MAX_PERCENT
    KRIGING_API void IDW_generate_grid_z_value(const IDW *self, double *grids, size_t grid_count, double max_percent);

    /// @brief generate grid z value
    /// @param self pointer to a kriging instance
    /// @param grids [IN x and y, OUT z]
    /// @param grid_count number of grid points (array size / 3)
    /// @param max_percent limited memory, default is USE_AVAILABLE_PHYSICAL_MEMORY_MAX_PERCENT
    /// @return 0 is success
    KRIGING_API int kriging_generate_grid_z_value(const kriging *self, double *grids, size_t grid_count, double max_percent);

#ifdef __cplusplus
}
#endif // __cplusplus
#endif // KRIGING_H
