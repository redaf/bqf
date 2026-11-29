
#ifndef BQF_INCLUDE_H
#define BQF_INCLUDE_H

#ifndef BQF_CDEC
#ifdef BQF_STATIC
#define BQF_CDEC static
#else
#define BQF_CDEC extern
#endif // BQF_STATIC
#endif // BQF_CDEC

struct bqf_filter;
struct bqf_state_df1;
struct bqf_state_tdf2;

BQF_CDEC void bqf_df1_f32(float                   *samples_out,
                          float const             *samples_in,
                          unsigned int             samples_count,
                          struct bqf_filter const *filters,
                          struct bqf_state_df1    *states,
                          unsigned int             filters_count);

BQF_CDEC void bqf_df1_f32_i(float                   *samples,
                            unsigned int             samples_count,
                            struct bqf_filter const *filters,
                            struct bqf_state_df1    *states,
                            unsigned int             filters_count);

BQF_CDEC void bqf_tdf2_f32(float                   *samples_out,
                           float const             *samples_in,
                           unsigned int             samples_count,
                           struct bqf_filter const *filters,
                           struct bqf_state_tdf2   *states,
                           unsigned int             filters_count);

BQF_CDEC void bqf_tdf2_f32_i(float                   *samples,
                             unsigned int             samples_count,
                             struct bqf_filter const *filters,
                             struct bqf_state_tdf2   *states,
                             unsigned int             filters_count);

struct bqf_filter
{
    float b0;
    float b1;
    float b2;
    float a1;
    float a2;
};

struct bqf_state_df1
{
    float x1;
    float x2;
    float y1;
    float y2;
};

struct bqf_state_tdf2
{
    float s1;
    float s2;
};

#endif // BQF_INCLUDE_H

#ifdef BQF_IMPLEMENTATION

#ifndef BQF_CDEF
#ifdef BQF_STATIC
#define BQF_CDEF static
#else
#define BQF_CDEF
#endif // BQF_STATIC
#endif // BQF_CDEF

BQF_CDEF void bqf_df1_f32(float                   *samples_out,
                          float const             *samples_in,
                          unsigned int             samples_count,
                          struct bqf_filter const *filters,
                          struct bqf_state_df1    *states,
                          unsigned int             filters_count)
{
    float const b0 = filters[0].b0;
    float const b1 = filters[0].b1;
    float const b2 = filters[0].b2;
    float const a1 = filters[0].a1;
    float const a2 = filters[0].a2;

    float x1 = states[0].x1;
    float x2 = states[0].x2;
    float y1 = states[0].y1;
    float y2 = states[0].y2;

    for (unsigned int i = 0; i < samples_count; i++)
    {
        float const x0 = samples_in[i];
        float const y0 = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
        y2 = y1;
        y1 = y0;
        x2 = x1;
        x1 = x0;
        samples_out[i] = y0;
    }

    states[0].x1 = x1;
    states[0].x2 = x2;
    states[0].y1 = y1;
    states[0].y2 = y2;

    bqf_df1_f32_i(&samples_out[1], samples_count, &filters[1], &states[1], filters_count - 1);
}

BQF_CDEF void bqf_df1_f32_i(float                   *samples,
                            unsigned int             samples_count,
                            struct bqf_filter const *filters,
                            struct bqf_state_df1    *states,
                            unsigned int             filters_count)
{
    for (unsigned int f = 0; f < filters_count; f++)
    {
        float const b0 = filters[f].b0;
        float const b1 = filters[f].b1;
        float const b2 = filters[f].b2;
        float const a1 = filters[f].a1;
        float const a2 = filters[f].a2;

        float x1 = states[f].x1;
        float x2 = states[f].x2;
        float y1 = states[f].y1;
        float y2 = states[f].y2;

        for (unsigned int i = 0; i < samples_count; i++)
        {
            float const x0 = samples[i];
            float const y0 = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
            y2 = y1;
            y1 = y0;
            x2 = x1;
            x1 = x0;
            samples[i] = y0;
        }

        states[f].x1 = x1;
        states[f].x2 = x2;
        states[f].y1 = y1;
        states[f].y2 = y2;
    }
}

BQF_CDEF void bqf_tdf2_f32(float                   *samples_out,
                           float const             *samples_in,
                           unsigned int             samples_count,
                           struct bqf_filter const *filters,
                           struct bqf_state_tdf2   *states,
                           unsigned int             filters_count)
{
    for (unsigned int f = 0; f < filters_count; f++)
    {
        float const b0 = filters[0].b0;
        float const b1 = filters[0].b1;
        float const b2 = filters[0].b2;
        float const a1 = filters[0].a1;
        float const a2 = filters[0].a2;

        float s1 = states[0].s1;
        float s2 = states[0].s2;

        for (unsigned int i = 0; i < samples_count; i++)
        {
            float const x0 = samples_in[i];
            float const y0 = b0 * x0 + s1;
            s1 = b1 * x0 - a1 * y0 + s2;
            s2 = b2 * x0 - a2 * y0;
            samples_out[i] = y0;
        }

        states[0].s1 = s1;
        states[0].s2 = s2;
    }

    bqf_tdf2_f32_i(&samples_out[1], samples_count, &filters[1], &states[1], filters_count - 1);
}

BQF_CDEF void bqf_tdf2_f32_i(float                   *samples,
                             unsigned int             samples_count,
                             struct bqf_filter const *filters,
                             struct bqf_state_tdf2   *states,
                             unsigned int             filters_count)
{
    for (unsigned int f = 0; f < filters_count; f++)
    {
        float const b0 = filters[f].b0;
        float const b1 = filters[f].b1;
        float const b2 = filters[f].b2;
        float const a1 = filters[f].a1;
        float const a2 = filters[f].a2;

        float s1 = states[f].s1;
        float s2 = states[f].s2;

        for (unsigned int i = 0; i < samples_count; i++)
        {
            float const x0 = samples[i];
            float const y0 = b0 * x0 + s1;
            s1 = b1 * x0 - a1 * y0 + s2;
            s2 = b2 * x0 - a2 * y0;
            samples[i] = y0;
        }

        states[f].s1 = s1;
        states[f].s2 = s2;
    }
}

#endif // BQF_IMPLEMENTATION
