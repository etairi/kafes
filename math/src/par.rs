//! The parallel iterators of the kafes crates (kafes-math, kafes-akita, kafes-greyhound,
//! kafes-hachi and kafes-jindo): with the feature `parallel` (on by default) loops that run on
//! Rayon's threads, and without it sequential stand-ins with the same names and methods, which
//! take the items on the calling thread, in order. The crates write their loops once against
//! [`loops`], [`join`] and [`current_num_threads`].
//!
//! With the feature, a loop of [`loops`] runs by Rayon's parallel iterators when Rayon's pool of
//! the calling thread has several threads, and as the sequential loop on the calling thread when
//! it has one (`RAYON_NUM_THREADS=1`, or a pool of one thread), so that one thread costs neither
//! Rayon's jobs nor the hand-over to the pool's thread ([`dispatch`]), and so does [`join`].
//! [`prelude`] is Rayon's prelude with the feature, as in kafes-math 0.1.2, and the stand-ins
//! without it.
//!
//! Every loop that they run in parallel returns what the sequential loop returns: its items are
//! independent, it collects in index order, and its reductions are exact sums (or other
//! associative and commutative operations on exact values), so neither the feature nor the number
//! of threads changes a result, which the tests check by running the crates both ways. This
//! module is for the kafes crates, not a general replacement of Rayon: it holds the methods they
//! use.

#[cfg(feature = "parallel")]
pub mod dispatch;

#[cfg(feature = "parallel")]
pub use dispatch::{current_num_threads, join};

/// The traits that give the parallel iterators: Rayon's prelude, or the stand-ins. The kafes
/// crates take theirs from [`loops`].
#[cfg(feature = "parallel")]
pub mod prelude {
    pub use rayon::prelude::*;
}

/// The traits that give the loops of the kafes crates: those of [`dispatch`], which run on the
/// calling thread when Rayon's pool of that thread has one thread and on Rayon's threads else, or
/// without the feature `parallel` the stand-ins of [`prelude`].
pub mod loops {
    #[cfg(feature = "parallel")]
    pub use super::dispatch::{
        IntoParallelIterator, IntoParallelRefIterator, IntoParallelRefMutIterator, Par,
        ParallelSlice, ParallelSliceMut, Source,
    };
    #[cfg(not(feature = "parallel"))]
    pub use super::prelude::*;
}

#[cfg(not(feature = "parallel"))]
pub use sequential::{current_num_threads, join};

/// The traits that give the parallel iterators: Rayon's prelude, or the stand-ins.
#[cfg(not(feature = "parallel"))]
pub mod prelude {
    pub use super::sequential::{
        IntoParallelIterator, IntoParallelRefIterator, IntoParallelRefMutIterator, ParallelSlice,
        ParallelSliceMut, Seq,
    };
}

#[cfg(not(feature = "parallel"))]
mod sequential {
    use core::iter::{Chain, Enumerate, FlatMap, Flatten, Map, Once, Zip};

    /// One thread: the calling one.
    pub fn current_num_threads() -> usize {
        1
    }

    /// `(a(), b())`, one after the other.
    pub fn join<A, B, RA, RB>(a: A, b: B) -> (RA, RB)
    where
        A: FnOnce() -> RA,
        B: FnOnce() -> RB,
    {
        (a(), b())
    }

    /// The items of an iterator one by one on the calling thread, with the methods of Rayon's
    /// parallel iterators that the kafes crates use, each as the sequential loop it stands for.
    #[derive(Clone, Debug)]
    pub struct Seq<I>(I);

    impl<I: Iterator> IntoIterator for Seq<I> {
        type Item = I::Item;
        type IntoIter = I;

        fn into_iter(self) -> I {
            self.0
        }
    }

    impl<I: Iterator> Seq<I> {
        /// `map`.
        pub fn map<R, F: FnMut(I::Item) -> R>(self, f: F) -> Seq<Map<I, F>> {
            Seq(self.0.map(f))
        }

        /// `zip`.
        pub fn zip<Z: IntoParallelIterator>(self, other: Z) -> Seq<Zip<I, Z::Iter>> {
            Seq(self.0.zip(other.into_par_iter().0))
        }

        /// `enumerate`.
        pub fn enumerate(self) -> Seq<Enumerate<I>> {
            Seq(self.0.enumerate())
        }

        /// `chain`.
        pub fn chain<C>(self, other: C) -> Seq<Chain<I, C::Iter>>
        where
            C: IntoParallelIterator<Item = I::Item>,
        {
            Seq(self.0.chain(other.into_par_iter().0))
        }

        /// `flat_map_iter`: the items of `f` of each item, in order.
        pub fn flat_map_iter<U, F>(self, f: F) -> Seq<FlatMap<I, U, F>>
        where
            U: IntoIterator,
            F: FnMut(I::Item) -> U,
        {
            Seq(self.0.flat_map(f))
        }

        /// `flat_map`: the items of `f` of each item, in order.
        pub fn flat_map<U, F>(self, mut f: F) -> Seq<impl Iterator<Item = U::Item>>
        where
            U: IntoParallelIterator,
            F: FnMut(I::Item) -> U,
        {
            Seq(self.0.flat_map(move |x| f(x).into_par_iter()))
        }

        /// `flatten`.
        pub fn flatten(self) -> Seq<Flatten<I>>
        where
            I::Item: IntoIterator,
        {
            Seq(self.0.flatten())
        }

        /// `with_min_len`: no effect on one thread.
        pub fn with_min_len(self, _min: usize) -> Self {
            self
        }

        /// `with_max_len`: no effect on one thread.
        pub fn with_max_len(self, _max: usize) -> Self {
            self
        }

        /// Rayon's `fold`: one fold of every item from `identity()`, as one partial result.
        pub fn fold<T, ID, F>(self, identity: ID, op: F) -> Seq<Once<T>>
        where
            ID: Fn() -> T,
            F: FnMut(T, I::Item) -> T,
        {
            Seq(core::iter::once(self.0.fold(identity(), op)))
        }

        /// Rayon's `try_fold`: one fold from `identity()` that stops at the first error, as one
        /// partial result.
        pub fn try_fold<T, E, ID, F>(self, identity: ID, op: F) -> Seq<Once<Result<T, E>>>
        where
            ID: Fn() -> T,
            F: FnMut(T, I::Item) -> Result<T, E>,
        {
            let mut iter = self.0;
            Seq(core::iter::once(iter.try_fold(identity(), op)))
        }

        /// Rayon's `reduce`: every item combined by `op`, from `identity()`.
        pub fn reduce<ID, F>(self, identity: ID, op: F) -> I::Item
        where
            ID: Fn() -> I::Item,
            F: FnMut(I::Item, I::Item) -> I::Item,
        {
            self.0.fold(identity(), op)
        }

        /// Rayon's `try_reduce`: the items' values combined by `op`, from `identity()`, or the
        /// first error.
        pub fn try_reduce<T, E, ID, F>(self, identity: ID, mut op: F) -> Result<T, E>
        where
            I: Iterator<Item = Result<T, E>>,
            ID: Fn() -> T,
            F: FnMut(T, T) -> Result<T, E>,
        {
            let mut acc = identity();
            for item in self.0 {
                acc = op(acc, item?)?;
            }
            Ok(acc)
        }

        /// `for_each`.
        pub fn for_each<F: FnMut(I::Item)>(self, f: F) {
            self.0.for_each(f);
        }

        /// `for_each_init`: one state from `init()` for every item.
        pub fn for_each_init<S, INIT, F>(self, init: INIT, mut f: F)
        where
            INIT: Fn() -> S,
            F: FnMut(&mut S, I::Item),
        {
            let mut state = init();
            for item in self.0 {
                f(&mut state, item);
            }
        }

        /// `try_for_each`: stops at the first error.
        pub fn try_for_each<E, F>(self, f: F) -> Result<(), E>
        where
            F: FnMut(I::Item) -> Result<(), E>,
        {
            let mut iter = self.0;
            iter.try_for_each(f)
        }

        /// `try_for_each_init`: one state from `init()`, stops at the first error.
        pub fn try_for_each_init<S, E, INIT, F>(self, init: INIT, mut f: F) -> Result<(), E>
        where
            INIT: Fn() -> S,
            F: FnMut(&mut S, I::Item) -> Result<(), E>,
        {
            let mut state = init();
            for item in self.0 {
                f(&mut state, item)?;
            }
            Ok(())
        }

        /// `map_init`: one state from `init()` for every item.
        pub fn map_init<S, R, INIT, F>(self, init: INIT, mut f: F) -> Seq<impl Iterator<Item = R>>
        where
            INIT: Fn() -> S,
            F: FnMut(&mut S, I::Item) -> R,
        {
            let mut state = init();
            Seq(self.0.map(move |item| f(&mut state, item)))
        }

        /// `collect`, in order.
        pub fn collect<C: FromIterator<I::Item>>(self) -> C {
            self.0.collect()
        }

        /// `sum`.
        pub fn sum<S: core::iter::Sum<I::Item>>(self) -> S {
            self.0.sum()
        }

        /// `count`.
        pub fn count(self) -> usize {
            self.0.count()
        }

        /// `all`.
        pub fn all<F: FnMut(I::Item) -> bool>(self, f: F) -> bool {
            let mut iter = self.0;
            iter.all(f)
        }

        /// `any`.
        pub fn any<F: FnMut(I::Item) -> bool>(self, f: F) -> bool {
            let mut iter = self.0;
            iter.any(f)
        }

        /// `max`.
        pub fn max(self) -> Option<I::Item>
        where
            I::Item: Ord,
        {
            self.0.max()
        }

        /// `min`.
        pub fn min(self) -> Option<I::Item>
        where
            I::Item: Ord,
        {
            self.0.min()
        }
    }

    /// `into_par_iter`: the items in order.
    pub trait IntoParallelIterator {
        /// The iterator.
        type Iter: Iterator<Item = Self::Item>;
        /// The items.
        type Item;

        /// The items, one by one.
        fn into_par_iter(self) -> Seq<Self::Iter>;
    }

    impl<T: IntoIterator> IntoParallelIterator for T {
        type Iter = T::IntoIter;
        type Item = T::Item;

        fn into_par_iter(self) -> Seq<T::IntoIter> {
            Seq(self.into_iter())
        }
    }

    /// `par_iter`: the items by reference, in order.
    pub trait IntoParallelRefIterator<'a> {
        /// The iterator.
        type Iter: Iterator;

        /// The items by reference, one by one.
        fn par_iter(&'a self) -> Seq<Self::Iter>;
    }

    impl<'a, T: 'a + ?Sized> IntoParallelRefIterator<'a> for T
    where
        &'a T: IntoIterator,
    {
        type Iter = <&'a T as IntoIterator>::IntoIter;

        fn par_iter(&'a self) -> Seq<Self::Iter> {
            Seq(self.into_iter())
        }
    }

    /// `par_iter_mut`: the items by mutable reference, in order.
    pub trait IntoParallelRefMutIterator<'a> {
        /// The iterator.
        type Iter: Iterator;

        /// The items by mutable reference, one by one.
        fn par_iter_mut(&'a mut self) -> Seq<Self::Iter>;
    }

    impl<'a, T: 'a + ?Sized> IntoParallelRefMutIterator<'a> for T
    where
        &'a mut T: IntoIterator,
    {
        type Iter = <&'a mut T as IntoIterator>::IntoIter;

        fn par_iter_mut(&'a mut self) -> Seq<Self::Iter> {
            Seq(self.into_iter())
        }
    }

    /// `par_chunks` and `par_chunks_exact` of a slice.
    pub trait ParallelSlice<T> {
        /// `par_chunks`.
        fn par_chunks(&self, size: usize) -> Seq<core::slice::Chunks<'_, T>>;
        /// `par_chunks_exact`.
        fn par_chunks_exact(&self, size: usize) -> Seq<core::slice::ChunksExact<'_, T>>;
    }

    impl<T> ParallelSlice<T> for [T] {
        fn par_chunks(&self, size: usize) -> Seq<core::slice::Chunks<'_, T>> {
            Seq(self.chunks(size))
        }

        fn par_chunks_exact(&self, size: usize) -> Seq<core::slice::ChunksExact<'_, T>> {
            Seq(self.chunks_exact(size))
        }
    }

    /// `par_chunks_mut` and `par_chunks_exact_mut` of a slice.
    pub trait ParallelSliceMut<T> {
        /// `par_chunks_mut`.
        fn par_chunks_mut(&mut self, size: usize) -> Seq<core::slice::ChunksMut<'_, T>>;
        /// `par_chunks_exact_mut`.
        fn par_chunks_exact_mut(&mut self, size: usize) -> Seq<core::slice::ChunksExactMut<'_, T>>;
    }

    impl<T> ParallelSliceMut<T> for [T] {
        fn par_chunks_mut(&mut self, size: usize) -> Seq<core::slice::ChunksMut<'_, T>> {
            Seq(self.chunks_mut(size))
        }

        fn par_chunks_exact_mut(&mut self, size: usize) -> Seq<core::slice::ChunksExactMut<'_, T>> {
            Seq(self.chunks_exact_mut(size))
        }
    }
}
