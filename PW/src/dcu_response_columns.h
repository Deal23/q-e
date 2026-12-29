// SPDX-License-Identifier: GPL-2.0-only AND MIT
// Included inside the private namespace of dcu_response_op.hip.
#pragma once

namespace columns72 {
constexpr int N = 72, A = N*N, V = A*N, L = 16, packed_planes = N/2;
static_assert(A % L == 0 && packed_planes * 2 == N, "invalid column geometry");

// check_map has already checked uniqueness and bounds. The input map
// is one-based, while slot and active are zero-based kernel indices.
struct Support {
    std::array<int,N> slot;
    std::vector<int> packed, active;
    bool make(const int *map, int n)
    {
        std::array<bool,A> used{};
        slot.fill(-1);
        packed.resize(n);
        active.clear();
        int planes = 0;
        for (int i = 0; i < n; ++i) {
            const int g = map[i]-1;
            int &plane = slot[g/A];
            if (plane < 0) {
                if (planes == packed_planes) return false;
                plane = planes++;
            }
            packed[i] = plane*A + g%A + 1;
            used[g%A] = true;
        }
        for (int i = 0; i < A; ++i) if (used[i]) active.push_back(i);
        return !active.empty();
    }
};

// 8,3,3 Stockham factorization. Arithmetic order informed by the open
// rocFFT radix-3 and radix-8 butterflies (ROCm/rocFFT, rocm-6.3.0).
// Copyright (C) 2016 - 2024 Advanced Micro Devices, Inc. All rights reserved.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.

// Use the same FP64 operations and permutations in the CPU check and the
// device kernel. Changing which product is rounded first can change CG work.
#define QE_COLUMN_INLINE __host__ __device__ __forceinline__
namespace column {
struct Table { Z w[64]; };

QE_COLUMN_INLINE Z minus(Z a, Z b) { return {a.x-b.x, a.y-b.y}; }
QE_COLUMN_INLINE Z twice_minus(Z a, Z d) { return {2*a.x-d.x, 2*a.y-d.y}; }

QE_COLUMN_INLINE void split(Z &a, Z &b)
{
    b = minus(a,b);
    a = twice_minus(a,b);
    return;
}

template<int sign> QE_COLUMN_INLINE void quarter(Z &a, Z &b)
{
    b = minus(a, Z{-sign*b.y, sign*b.x});
    a = twice_minus(a,b);
    return;
}

template<int sign, int real> QE_COLUMN_INLINE void diagonal(Z &a, Z &b)
{
    constexpr double h = 0.70710678118654752440084436210485;
    const double x = fma(-real*h,b.x,a.x);
    const double y = fma(-real*h,b.y,a.y);
    const Z d{fma(sign*h,b.y,x), fma(-sign*h,b.x,y)};
    a = twice_minus(a,d);
    b = d;
    return;
}

template<int sign> QE_COLUMN_INLINE void eight(Z *x)
{
    Z s = x[1]; x[1] = x[4]; x[4] = s;
    s = x[3]; x[3] = x[6]; x[6] = s;
    #pragma unroll
    for (int i = 0; i < 8; i += 2) split(x[i],x[i+1]);
    #pragma unroll
    for (int i = 0; i < 8; i += 4) {
        split(x[i],x[i+2]);
        quarter<sign>(x[i+1],x[i+3]);
    }
    split(x[0],x[4]);
    diagonal<sign, 1>(x[1],x[5]);
    quarter<sign>(x[2],x[6]);
    diagonal<sign,-1>(x[3],x[7]);
    return;
}

QE_COLUMN_INLINE Z phase(Z z, Z w)
{
    return {fma(z.x,w.x,-z.y*w.y), fma(z.y,w.x,z.x*w.y)};
}

template<int sign> QE_COLUMN_INLINE void three(Z &a, Z &b, Z &c, int k, const Table &t)
{
    b = phase(b,t.w[2*k]);
    c = phase(c,t.w[2*k+1]);
    const Z out{(a.x+b.x)+c.x, (a.y+b.y)+c.y};
    const Z base{a.x-0.5*(b.x+c.x), a.y-0.5*(b.y+c.y)};
    const Z u = minus(b,c);
    constexpr double q = sign*0.86602540378443864676372317075294;
    b = {fma(-q,u.y,base.x), fma(q,u.x,base.y)};
    c = {fma(q,u.y,base.x), fma(-q,u.x,base.y)};
    a = out;
    return;
}

template<int sign> void scalar(const Z *src, Z *dst, const Table &t)
{
    Z a[N], b[N];
    for (int r = 0; r < 9; ++r) {
        Z x[8];
        for (int j = 0; j < 8; ++j) x[j] = src[r+9*j];
        eight<sign>(x);
        for (int j = 0; j < 8; ++j) a[r*8+j] = x[j];
    }
    for (int i = 0; i < 24; ++i) {
        three<sign>(a[i],a[i+24],a[i+48],i%8,t);
        for (int j = 0; j < 3; ++j) b[(i/8)*24+i%8+j*8] = a[i+j*24];
    }
    for (int i = 0; i < 24; ++i) {
        three<sign>(b[i],b[i+24],b[i+48],8+i,t);
        for (int j = 0; j < 3; ++j) dst[i+j*24] = b[i+j*24];
    }
    return;
}
} // namespace column
#undef QE_COLUMN_INLINE
using column::Table;

// Reuse the forward plan and the existing scratch grids before any physical
// data are written there. Four impulses give the rotation factors used by
// this library. Reject unexpected rounding with twelve independent columns.
struct Roots {
    Table table[2]{};
    bool ready = false;

    template<int sign>
    static void verify(Table &t, const std::vector<Z> &in, const std::vector<Z> &out)
    {
        for (int j = 0; j < 32; ++j)
            for (int r = 0; r < 2; ++r)
                t.w[2*j+r] = out[((j < 8 ? 0 : 2)+r)*A + (j < 8 ? j : j-8)*N];
        Z x[N], y[N];
        for (int b = 4; b < 16; ++b) {
            for (int i = 0; i < N; ++i) x[i] = in[b*A+i*N];
            column::scalar<sign>(x, y, t);
            for (int i = 0; i < N; ++i) {
                if (!std::isfinite(y[i].x) || !std::isfinite(y[i].y) ||
                    std::memcmp(&y[i], &out[b*A+i*N], sizeof(Z)))
                    fail("column transform failed the synthetic rounding check");
            }
        }
        return;
    }
    void prepare(hipfftHandle plan, hipStream_t stream, Z *src, Z *dst, int tile)
    {
        if (ready) return;
        std::vector<Z> in(16*A, Z{0.,0.}), out(in.size());
        std::mt19937_64 rng(300);
        std::uniform_real_distribution<double> u(-1.,1.);
        const int at[] = {3,6,1,2};
        for (int b = 0; b < 4; ++b) in[b*A+at[b]*N] = {1.,0.};
        for (int b = 4; b < 16; ++b)
            for (int i = 0; i < N; ++i)
                if (b%2 || i < 18 || i >= 55) in[b*A+i*N] = {u(rng),u(rng)};
        CHECK(hipMemsetAsync(src, 0, size_t(tile)*V*sizeof(Z), stream));
        for (int j = 0; j < 2; ++j) {
            CHECK(hipMemcpyAsync(src, in.data(), in.size()*sizeof(Z), hipMemcpyHostToDevice, stream));
            CHECK(hipfftExecZ2Z(plan, src, dst, j ? HIPFFT_FORWARD : HIPFFT_BACKWARD));
            CHECK(hipMemcpyAsync(out.data(), dst, out.size()*sizeof(Z), hipMemcpyDeviceToHost, stream));
            CHECK(hipStreamSynchronize(stream));
            if (j) verify<-1>(table[j], in, out);
            else verify<1>(table[j], in, out);
        }
        ready = true;
        return;
    }
};

__device__ __forceinline__ Z scale(Z z, double v) { return {z.x*v,z.y*v}; }
// One 384-thread block owns 16 full columns. Backward reads compact
// planes. Forward skips columns absent from the reciprocal support.
template<int sign>
__global__ void columns(const Z* __restrict__ src,Z* __restrict__ dst,const int* slot,
                        int nz,const double* v,const int* active,int count,const Table* table){
    __shared__ Z buf[N][L];
    const int lane=threadIdx.x,r=threadIdx.y,b=blockIdx.y;
    const int i=blockIdx.x*L+lane;
    const int col=sign>0?i:(i<count?active[i]:0);
    if(r<9){
        Z x[8];
        #pragma unroll
        for(int j=0;j<8;j++){
            int plane=sign>0?slot[r+9*j]:r+9*j;
            x[j]=plane>=0?src[b*(sign>0?nz*A:V)+plane*A+col]:Z{0.,0.};
        }
        column::eight<sign>(x);
        #pragma unroll
        for(int j=0;j<8;j++)buf[8*r+j][lane]=x[j];
    }
    __syncthreads();
    Z a=buf[r][lane],d=buf[r+24][lane],e=buf[r+48][lane];
    column::three<sign>(a,d,e,r%8,*table);
    __syncthreads();
    int index=24*(r/8)+r%8;
    buf[index][lane]=a;buf[index+8][lane]=d;buf[index+16][lane]=e;
    __syncthreads();
    Z z[3]={buf[r][lane],buf[r+24][lane],buf[r+48][lane]};
    column::three<sign>(z[0],z[1],z[2],8+r,*table);
    if(sign>0 || i<count){
        #pragma unroll
        for(int j=0;j<3;j++){
            int h=(r+24*j)*A+col;
            dst[b*V+h]=sign>0?scale(z[j],v[h]):z[j];
        }
    }
    return;
}

template<int sign>
void launch(int live, const Z *src, Z *dst, const int *slot, const double *v,
            const int *active, int count, const Table *table, hipStream_t stream)
{
    const dim3 blocks(sign > 0 ? A/L : (count+L-1)/L, live);
    columns<sign><<<blocks,dim3(L,24),0,stream>>>(src, dst, slot, packed_planes,
                                                  v, active, count, table);
    check(hipGetLastError(), "column transform launch");
    return;
}
} // namespace columns72
