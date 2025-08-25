#include <windows.h>
#include <stdlib.h>
#include <math.h>
#include "cblas.h"
#include "lapacke.h"
#include "kriging.h"

static DWORDLONG available_physical_memory_byte()
{
    MEMORYSTATUSEX s;
    s.dwLength = sizeof(MEMORYSTATUSEX);
    if (GlobalMemoryStatusEx(&s))
    {
        return s.ullAvailPhys;
    }
    return 0;
}

int IDW_new(IDW *self, const double *points, size_t point_count, double alpha, double r, double e, unsigned char strict)
{
    if (self->points != NULL)
    {
        return IDW_OR_KRIGING_NEW_ERROR004;
    }
    if (strict != 0 && r <= 0)
    {
        return IDW_OR_KRIGING_NEW_ERROR001;
    }
    if (points == NULL || point_count == 0)
    {
        return IDW_OR_KRIGING_NEW_ERROR002;
    }
    size_t s = sizeof(double) * point_count * 3;
    self->points = malloc(s);
    memcpy(self->points, points, s);
    self->point_count = point_count;
    self->alpha = alpha;
    self->r = r;
    self->e = e;
    self->strict = strict;
    return IDW_OR_KRIGING_NEW_SUCCESS;
}
void IDW_delete(IDW *self)
{
    free(self->points);
    self->points = NULL;
    self->point_count = 0;
}

static double distance_xy(const double *p1, const double *p2)
{
    if (p1 == p2)
    {
        return 0.0;
    }
    double dx = p1[0] - p2[0];
    double dy = p1[1] - p2[1];
    return sqrt(dx * dx + dy * dy);
}

static double IDW_get_p(const IDW *self, const double *p1, const double *p2)
{
    double d = distance_xy(p1, p2);
    if (self->strict)
    {
        if (d < self->r)
        {
            return NAN;
        }
        return pow(d, -self->alpha);
    }
    return pow(d + self->e, -self->alpha);
}

static void IDW_generate_grid_z_value_use_memory_optimization(const IDW *self, double *grids, size_t grid_count)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return;
    }
    double *ps = malloc(sizeof(double) * self->point_count);
    for (size_t i = 0; i < grid_count; i++)
    {
        double sum_p = 0;
        for (size_t j = 0; j < self->point_count; j++)
        {
            double p = IDW_get_p(self, grids + i * 3, self->points + j * 3);
            if (isnan(p))
            {
                sum_p = NAN;
                break;
            }
            else
            {
                ps[j] = p;
                sum_p += p;
            }
        }
        if (isnan(sum_p))
        {
            grids[i * 3 + 2] = NAN;
        }
        else
        {
            double new_z = 0;
            for (size_t j = 0; j < self->point_count; j++)
            {
                new_z += ps[j] / sum_p * self->points[j * 3 + 2];
            }
            grids[i * 3 + 2] = new_z;
        }
    }
    free(ps);
}
static void IDW_generate_grid_z_value_use_speed_optimization(const IDW *self, double *grids, size_t grid_count)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return;
    }
    double *p = malloc(sizeof(double) * grid_count * self->point_count);
    double *p_sum = malloc(sizeof(double) * grid_count);

    for (size_t i = 0; i < grid_count; i++)
    {
        p_sum[i] = 0;
        for (size_t j = 0; j < self->point_count; j++)
        {
            double v = IDW_get_p(self, grids + i * 3, self->points + j * 3);
            p[i * self->point_count + j] = v;
            p_sum[i] += v;
        }
        for (size_t j = 0; j < self->point_count; j++)
        {
            p[i * self->point_count + j] /= p_sum[i];
        }
    }
    free(p_sum);
    double *z = malloc(sizeof(double) * self->point_count);
    for (size_t j = 0; j < self->point_count; j++)
    {
        z[j] = self->points[j * 3 + 2];
    }
    cblas_dgemv(
        CblasRowMajor,
        CblasNoTrans,
        grid_count,
        self->point_count,
        1,
        p,
        self->point_count,
        z,
        1,
        0,
        grids + 2,
        3);
    free(p);
    free(z);
}

void IDW_generate_grid_z_value(const IDW *self, double *grids, size_t grid_count, double max_percent)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return;
    }
    double need_memory = (double)sizeof(double) * self->point_count * grid_count;
    if (need_memory > max_percent * available_physical_memory_byte())
    {
        IDW_generate_grid_z_value_use_memory_optimization(self, grids, grid_count);
    }
    else
    {
        IDW_generate_grid_z_value_use_speed_optimization(self, grids, grid_count);
    }
}
static int kriging_fitting_line(kriging *self, const double *points, size_t point_count)
{
    if (point_count < 2)
    {
        return -1;
    }
    size_t row = point_count * (point_count - 1) / 2;
    size_t row_size = sizeof(double) * row;
    double *m1 = malloc(row_size);
    double *m2 = malloc(row_size);
    size_t index = 0;
    for (size_t i = 0; i < point_count; i++)
    {
        for (size_t j = i + 1; j < point_count; j++)
        {
            double dz = points[3 * i + 2] - points[3 * j + 2];
            double d = distance_xy(points + 3 * i + 2, points + 3 * j + 2);
            double v = 0.5 * dz * dz;
            m1[index] = d;
            m2[index] = v;
            index++;
        }
    }
    lapack_int ret = LAPACKE_dgels(CblasRowMajor, 'N', row, 1, 1, m1, 1, m2, 1);
    if (ret == 0)
    {
        self->result[0] = m2[0];
    }
    free(m2);
    free(m1);
    if (ret != 0)
    {
        return ret;
    }
    if (self->result[0] < 0)
    {
        return -1;
    }
    self->use_linear = 1;
    return 0;
}
static int kriging_fitting_sphere(kriging *self, const double *points, size_t point_count)
{
    if (point_count < 3)
    {
        return -1;
    }
    size_t row = point_count * (point_count - 1) / 2;
    size_t row_size = sizeof(double) * row;
    double *m1 = malloc(row_size * 3);
    double *m2 = malloc(row_size);
    size_t index = 0;
    for (size_t i = 0; i < point_count; i++)
    {
        for (size_t j = i + 1; j < point_count; j++)
        {
            double dz = points[3 * i + 2] - points[3 * j + 2];
            double d = distance_xy(points + 3 * i + 2, points + 3 * j + 2);
            double v = 0.5 * dz * dz;
            m1[index * 3] = 1;
            m1[index * 3 + 1] = d;
            m1[index * 3 + 2] = d * d * d;
            m2[index] = v;
            index++;
        }
    }
    lapack_int ret = LAPACKE_dgels(CblasRowMajor, 'N', row, 3, 1, m1, 3, m2, 1);
    if (ret == 0)
    {
        for (size_t i = 0; i < 3; i++)
        {
            self->result[i] = m2[i];
        }
    }
    free(m2);
    free(m1);
    if (ret != 0)
    {
        return ret;
    }
    if (self->result[0] == 0 && self->result[1] == 0)
    {
        return -1;
    }
    double asqr = -self->result[1] / 3.0 / self->result[2];
    if (asqr < 0)
    {
        return -1;
    }
    double a = self->a = sqrt(asqr);
    double c = 2.0 / 3.0 * a * self->result[1];
    self->c0pc = self->result[0] + c;
    if (self->result[0] < 0 || c < 0)
    {
        return -1;
    }
    self->use_linear = 0;
    return 0;
}
static double kriging_get_model_value_at(const kriging *self, double distance)
{
    if (self->use_linear)
    {
        return self->result[0] * distance;
    }
    return distance > self->a
               ? self->c0pc
               : self->result[0] + self->result[1] * distance + self->result[2] * distance * distance * distance;
}

int kriging_new(kriging *self, const double *points, size_t point_count, double r, unsigned char strict, size_t max_point_count)
{
    if (self->points != NULL || self->semi != NULL)
    {
        return IDW_OR_KRIGING_NEW_ERROR004;
    }
    if (strict != 0 && r <= 0)
    {
        return IDW_OR_KRIGING_NEW_ERROR001;
    }
    if (points == NULL || point_count == 0)
    {
        return IDW_OR_KRIGING_NEW_ERROR002;
    }
    if (point_count > max_point_count)
    {
        return KRIGING_NEW_ERROR003;
    }
    int ret = kriging_fitting_sphere(self, points, point_count);
    if (ret != 0)
    {
        ret = kriging_fitting_line(self, points, point_count);
        if (ret != 0)
        {
            return ret;
        }
    }
    size_t s = sizeof(double) * point_count * 3;
    self->points = malloc(s);
    memcpy(self->points, points, s);
    self->point_count = point_count;
    self->semi_count = (point_count + 1) * (point_count + 1);
    self->semi = malloc(sizeof(double) * self->semi_count);
    for (size_t i = 0; i < point_count + 1; i++)
    {
        for (size_t j = 0; j < point_count + 1; j++)
        {
            double *v = self->semi + i * (point_count + 1) + j;
            if (i < point_count && j < point_count)
            {
                double d = distance_xy(points + 3 * i, points + 3 * j);
                *v = d;
            }
            else if (i == point_count && j == point_count)
            {
                *v = 0;
            }
            else
            {
                *v = 1;
            }
        }
    }
    self->r = r;
    self->strict = strict;
    return 0;
}

static size_t kriging_get_max_grid_count(const kriging *self, double max_percent, size_t memory)
{
    double double_count = memory * max_percent / sizeof(double);
    size_t row_count = self->point_count + 1;
    double semi_count = row_count * row_count;
    double result = double_count - semi_count * 2;
    result /= 2;
    result /= row_count;
    if (result < 1)
    {
        return 1;
    }
    return (size_t)result;
}

static int process(const kriging *self, double *grids, size_t grid_count, double *zs)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return 0;
    }
    size_t p_row = self->point_count + 1;
    double *p = malloc(sizeof(double) * p_row * grid_count);
    for (size_t i = 0; i < p_row; i++)
    {
        for (size_t j = 0; j < grid_count; j++)
        {
            double *v = p + i * grid_count + j;
            if (i < self->point_count)
            {
                double d = distance_xy(self->points + 3 * i, grids + 3 * j);
                if (self->strict && d < self->r)
                {
                    *v = INFINITY;
                }
                else
                {
                    *v = kriging_get_model_value_at(self, d);
                }
            }
            else
            {
                *v = 1.0;
            }
        }
    }
    size_t semi_size = sizeof(double) * self->semi_count;
    double *semi_copy = malloc(semi_size);
    memcpy(semi_copy, self->semi, semi_size);
    lapack_int *ipiv = malloc(sizeof(lapack_int) * p_row);
    lapack_int ret = LAPACKE_dgesv(CblasRowMajor, p_row, grid_count, semi_copy, p_row, ipiv, p, grid_count);
    free(ipiv);
    free(semi_copy);
    if (ret != 0)
    {
        free(p);
        return ret;
    }
    double *result = calloc(grid_count, sizeof(double));
    cblas_dgemv(CblasRowMajor, CblasTrans, p_row, grid_count, 1, p, grid_count, zs, 1, 0, result, 1);
    for (size_t i = 0; i < grid_count; i++)
    {
        grids[3 * i + 2] = result[i];
    }
    free(result);
    free(p);
    return 0;
}

static int kriging_generate_grid_z_value_use_memory_optimization(const kriging *self, double *grids, size_t grid_count, size_t memory, double max_percent)
{
    size_t group_count = kriging_get_max_grid_count(self, max_percent, memory);
    size_t remain = grid_count % group_count;
    int failed = 0;
    size_t last = grid_count - remain;
    double *zs = malloc(sizeof(double) * self->point_count + 1);
    for (size_t i = 0; i < self->point_count; i++)
    {
        zs[i] = self->points[3 * i + 2];
    }
    zs[self->point_count] = 0;
    for (size_t i = 0; i < last; i += group_count)
    {
        if (failed)
        {
            break;
        }
        failed = process(self, grids + 3 * i, group_count, zs);
    }
    if (!failed && remain > 0)
    {
        failed = process(self, grids + 3 * last, remain, zs);
    }

    free(zs);
    return failed;
}

static int kriging_generate_grid_z_value_use_speed_optimization(const kriging *self, double *grids, size_t grid_count)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return 0;
    }
    size_t p_row = self->point_count + 1;
    double *p = malloc(sizeof(double) * p_row * grid_count);
    for (size_t i = 0; i < p_row; i++)
    {
        for (size_t j = 0; j < grid_count; j++)
        {
            double *v = p + i * grid_count + j;
            if (i < self->point_count)
            {
                double d = distance_xy(self->points + 3 * i, grids + 3 * j);
                if (self->strict && d < self->r)
                {
                    *v = INFINITY;
                }
                else
                {
                    *v = kriging_get_model_value_at(self, d);
                }
            }
            else
            {
                *v = 1.0;
            }
        }
    }
    size_t semi_size = sizeof(double) * self->semi_count;
    double *semi_copy = malloc(semi_size);
    memcpy(semi_copy, self->semi, semi_size);
    lapack_int *ipiv = malloc(sizeof(lapack_int) * p_row);
    lapack_int ret = LAPACKE_dgesv(CblasRowMajor, p_row, grid_count, semi_copy, p_row, ipiv, p, grid_count);
    free(ipiv);
    free(semi_copy);
    if (ret != 0)
    {
        free(p);
        return ret;
    }
    double *zs = malloc(sizeof(double) * p_row);
    for (size_t i = 0; i < self->point_count; i++)
    {
        zs[i] = self->points[3 * i + 2];
    }
    zs[self->point_count] = 0;
    double *result = calloc(grid_count, sizeof(double));
    cblas_dgemv(CblasRowMajor, CblasTrans, p_row, grid_count, 1, p, grid_count, zs, 1, 0, result, 1);
    for (size_t i = 0; i < grid_count; i++)
    {
        grids[3 * i + 2] = result[i];
    }
    free(result);
    free(zs);
    free(p);
    return 0;
}

static double kriging_get_max_memory(const kriging *self, size_t grid_count)
{
    double row_count = (double)(self->point_count + 1);
    double semi_count = row_count * row_count;
    double p_count = row_count * grid_count;
    return (semi_count * 2 + p_count * 2) * sizeof(double);
}

int kriging_generate_grid_z_value(const kriging *self, double *grids, size_t grid_count, double max_percent)
{
    if (self == NULL || grids == NULL || grid_count == 0)
    {
        return 0;
    }
    double need_memory = kriging_get_max_memory(self, grid_count);
    size_t memory = available_physical_memory_byte();
    if (need_memory > max_percent * memory)
    {
        return kriging_generate_grid_z_value_use_memory_optimization(self, grids, grid_count, memory, max_percent);
    }
    return kriging_generate_grid_z_value_use_speed_optimization(self, grids, grid_count);
}

void kriging_delete(kriging *self)
{
    free(self->points);
    self->points = NULL;
    self->point_count = 0;
    free(self->semi);
    self->semi = NULL;
    self->semi_count = 0;
}
