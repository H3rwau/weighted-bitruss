#include "time.hpp"

double getWallTime()
{
    struct timeval time;
    if (gettimeofday(&time, nullptr))
    {
        return 0;
    }
    return (double)time.tv_sec + (double)time.tv_usec * .000001;
}