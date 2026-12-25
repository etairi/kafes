//! The loops with the feature `parallel`: a loop is described by its source and its adapters,
//! and its last method runs it, on the calling thread with the standard iterators when Rayon's
//! pool of that thread has one thread, else with Rayon's parallel iterators.
//!
//! On one thread Rayon still hands the work to the pool's own thread, which is not the calling
//! one, and splits it into jobs: the calling thread waits for every loop, and the pool's thread
//! allocates from its own arena of the allocator. Running the loop where it is called avoids
//! both. Every loop of the kafes crates returns what its sequential loop returns (the module
//! documentation of [`crate::par`]), so the two ways give the same results.

use rayon::iter::{
    FromParallelIterator, IndexedParallelIterator, IntoParallelIterator as RayonIntoParallel,
    ParallelIterator,
};

/// Whether loops run on the calling thread: Rayon's pool of the calling thread (the global
/// pool outside any pool) has one thread.
#[inline]
fn on_caller() -> bool {
    rayon::current_num_threads() == 1
}

/// The threads of Rayon's pool of the calling thread.
pub fn current_num_threads() -> usize {
    rayon::current_num_threads()
}

/// `(a(), b())`: one after the other on the calling thread when its pool has one thread, else
/// by `rayon::join`.
pub fn join<A, B, RA, RB>(a: A, b: B) -> (RA, RB)
where
    A: FnOnce() -> RA + Send,
    B: FnOnce() -> RB + Send,
    RA: Send,
    RB: Send,
{
    if on_caller() {
        (a(), b())
    } else {
        rayon::join(a, b)
    }
}

/// A loop before it runs: the Rayon iterator and the standard iterator of the same items, one of
/// which its last method builds.
pub trait Source: Sized {
    /// The items.
    type Item: Send;
    /// The loop as Rayon's parallel iterator.
    type Rayon: ParallelIterator<Item = Self::Item>;
    /// The loop as a standard iterator, in order.
    type Seq: Iterator<Item = Self::Item>;

    /// Rayon's parallel iterator.
    fn rayon(self) -> Self::Rayon;

    /// The standard iterator.
    fn seq(self) -> Self::Seq;
}

/// A parallel loop of the kafes crates, with the methods of Rayon's parallel iterators that they
/// use: each adapter returns another loop, and each last method runs it (module documentation).
#[derive(Clone, Debug)]
pub struct Par<S>(S);

/// The items of a value that both Rayon and the standard library iterate, with the same items
/// (ranges, vectors, slices and references to them).
#[derive(Clone, Debug)]
pub struct Items<T>(T);

impl<T> Source for Items<T>
where
    T: RayonIntoParallel + IntoIterator<Item = <T as RayonIntoParallel>::Item>,
{
    type Item = <T as RayonIntoParallel>::Item;
    type Rayon = <T as RayonIntoParallel>::Iter;
    type Seq = <T as IntoIterator>::IntoIter;

    fn rayon(self) -> Self::Rayon {
        RayonIntoParallel::into_par_iter(self.0)
    }

    fn seq(self) -> Self::Seq {
        IntoIterator::into_iter(self.0)
    }
}

/// `par_chunks`.
#[derive(Debug)]
pub struct Chunks<'a, T>(&'a [T], usize);

impl<'a, T: Sync + 'a> Source for Chunks<'a, T> {
    type Item = &'a [T];
    type Rayon = rayon::slice::Chunks<'a, T>;
    type Seq = core::slice::Chunks<'a, T>;

    fn rayon(self) -> Self::Rayon {
        rayon::slice::ParallelSlice::par_chunks(self.0, self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.chunks(self.1)
    }
}

/// `par_chunks_exact`.
#[derive(Debug)]
pub struct ChunksExact<'a, T>(&'a [T], usize);

impl<'a, T: Sync + 'a> Source for ChunksExact<'a, T> {
    type Item = &'a [T];
    type Rayon = rayon::slice::ChunksExact<'a, T>;
    type Seq = core::slice::ChunksExact<'a, T>;

    fn rayon(self) -> Self::Rayon {
        rayon::slice::ParallelSlice::par_chunks_exact(self.0, self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.chunks_exact(self.1)
    }
}

/// `par_chunks_mut`.
#[derive(Debug)]
pub struct ChunksMut<'a, T>(&'a mut [T], usize);

impl<'a, T: Send + 'a> Source for ChunksMut<'a, T> {
    type Item = &'a mut [T];
    type Rayon = rayon::slice::ChunksMut<'a, T>;
    type Seq = core::slice::ChunksMut<'a, T>;

    fn rayon(self) -> Self::Rayon {
        rayon::slice::ParallelSliceMut::par_chunks_mut(self.0, self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.chunks_mut(self.1)
    }
}

/// `par_chunks_exact_mut`.
#[derive(Debug)]
pub struct ChunksExactMut<'a, T>(&'a mut [T], usize);

impl<'a, T: Send + 'a> Source for ChunksExactMut<'a, T> {
    type Item = &'a mut [T];
    type Rayon = rayon::slice::ChunksExactMut<'a, T>;
    type Seq = core::slice::ChunksExactMut<'a, T>;

    fn rayon(self) -> Self::Rayon {
        rayon::slice::ParallelSliceMut::par_chunks_exact_mut(self.0, self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.chunks_exact_mut(self.1)
    }
}

/// `map`.
#[derive(Clone, Debug)]
pub struct Map<S, F>(S, F);

impl<S: Source, F, R> Source for Map<S, F>
where
    F: Fn(S::Item) -> R + Sync + Send,
    R: Send,
{
    type Item = R;
    type Rayon = rayon::iter::Map<S::Rayon, F>;
    type Seq = core::iter::Map<S::Seq, F>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().map(self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().map(self.1)
    }
}

/// `zip`.
#[derive(Clone, Debug)]
pub struct Zip<A, B>(A, B);

impl<A: Source, B: Source> Source for Zip<A, B>
where
    A::Rayon: IndexedParallelIterator,
    B::Rayon: IndexedParallelIterator,
{
    type Item = (A::Item, B::Item);
    type Rayon = rayon::iter::Zip<A::Rayon, B::Rayon>;
    type Seq = core::iter::Zip<A::Seq, B::Seq>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().zip(self.1.rayon())
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().zip(self.1.seq())
    }
}

/// `enumerate`.
#[derive(Clone, Debug)]
pub struct Enumerate<S>(S);

impl<S: Source> Source for Enumerate<S>
where
    S::Rayon: IndexedParallelIterator,
{
    type Item = (usize, S::Item);
    type Rayon = rayon::iter::Enumerate<S::Rayon>;
    type Seq = core::iter::Enumerate<S::Seq>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().enumerate()
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().enumerate()
    }
}

/// `chain`.
#[derive(Clone, Debug)]
pub struct Chain<A, B>(A, B);

impl<A: Source, B: Source<Item = A::Item>> Source for Chain<A, B> {
    type Item = A::Item;
    type Rayon = rayon::iter::Chain<A::Rayon, B::Rayon>;
    type Seq = core::iter::Chain<A::Seq, B::Seq>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().chain(self.1.rayon())
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().chain(self.1.seq())
    }
}

/// `flat_map_iter`.
#[derive(Clone, Debug)]
pub struct FlatMapIter<S, F>(S, F);

impl<S: Source, F, U> Source for FlatMapIter<S, F>
where
    F: Fn(S::Item) -> U + Sync + Send,
    U: IntoIterator,
    U::Item: Send,
{
    type Item = U::Item;
    type Rayon = rayon::iter::FlatMapIter<S::Rayon, F>;
    type Seq = core::iter::FlatMap<S::Seq, U, F>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().flat_map_iter(self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().flat_map(self.1)
    }
}

/// `flat_map`, whose function returns values that both Rayon and the standard library iterate.
#[derive(Clone, Debug)]
pub struct FlatMap<S, F>(S, F);

impl<S: Source, F, U> Source for FlatMap<S, F>
where
    F: Fn(S::Item) -> U + Sync + Send,
    U: RayonIntoParallel + IntoIterator<Item = <U as RayonIntoParallel>::Item>,
{
    type Item = <U as RayonIntoParallel>::Item;
    type Rayon = rayon::iter::FlatMap<S::Rayon, F>;
    type Seq = core::iter::FlatMap<S::Seq, U, F>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().flat_map(self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().flat_map(self.1)
    }
}

/// `flatten`.
#[derive(Clone, Debug)]
pub struct Flatten<S>(S);

impl<S: Source> Source for Flatten<S>
where
    S::Item: RayonIntoParallel + IntoIterator<Item = <S::Item as RayonIntoParallel>::Item>,
{
    type Item = <S::Item as RayonIntoParallel>::Item;
    type Rayon = rayon::iter::Flatten<S::Rayon>;
    type Seq = core::iter::Flatten<S::Seq>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().flatten()
    }

    fn seq(self) -> Self::Seq {
        self.0.seq().flatten()
    }
}

/// `with_min_len`: no effect on the calling thread.
#[derive(Clone, Debug)]
pub struct MinLen<S>(S, usize);

impl<S: Source> Source for MinLen<S>
where
    S::Rayon: IndexedParallelIterator,
{
    type Item = S::Item;
    type Rayon = rayon::iter::MinLen<S::Rayon>;
    type Seq = S::Seq;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().with_min_len(self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.seq()
    }
}

/// `with_max_len`: no effect on the calling thread.
#[derive(Clone, Debug)]
pub struct MaxLen<S>(S, usize);

impl<S: Source> Source for MaxLen<S>
where
    S::Rayon: IndexedParallelIterator,
{
    type Item = S::Item;
    type Rayon = rayon::iter::MaxLen<S::Rayon>;
    type Seq = S::Seq;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().with_max_len(self.1)
    }

    fn seq(self) -> Self::Seq {
        self.0.seq()
    }
}

/// Rayon's `fold`: on the calling thread, one fold of every item from `identity()`, as one
/// partial result.
#[derive(Clone, Debug)]
pub struct Fold<S, ID, F>(S, ID, F);

impl<S: Source, ID, F, T> Source for Fold<S, ID, F>
where
    ID: Fn() -> T + Sync + Send,
    F: Fn(T, S::Item) -> T + Sync + Send,
    T: Send,
{
    type Item = T;
    type Rayon = rayon::iter::Fold<S::Rayon, ID, F>;
    type Seq = core::iter::Once<T>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().fold(self.1, self.2)
    }

    fn seq(self) -> Self::Seq {
        core::iter::once(self.0.seq().fold((self.1)(), self.2))
    }
}

/// Rayon's `try_fold`: on the calling thread, one fold from `identity()` that stops at the first
/// error, as one partial result.
#[derive(Clone, Debug)]
pub struct TryFold<S, ID, F>(S, ID, F);

impl<S: Source, ID, F, T, E> Source for TryFold<S, ID, F>
where
    ID: Fn() -> T + Sync + Send,
    F: Fn(T, S::Item) -> Result<T, E> + Sync + Send,
    T: Send,
    E: Send,
{
    type Item = Result<T, E>;
    type Rayon = rayon::iter::TryFold<S::Rayon, Result<T, E>, ID, F>;
    type Seq = core::iter::Once<Result<T, E>>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().try_fold(self.1, self.2)
    }

    fn seq(self) -> Self::Seq {
        let mut iter = self.0.seq();
        core::iter::once(iter.try_fold((self.1)(), self.2))
    }
}

/// `map_init`: on the calling thread, one state from `init()` for every item.
#[derive(Clone, Debug)]
pub struct MapInit<S, INIT, F>(S, INIT, F);

/// The standard iterator of [`MapInit`]: the items mapped with one state.
#[derive(Debug)]
pub struct WithState<I, T, F> {
    items: I,
    state: T,
    f: F,
}

impl<I: Iterator, T, F: Fn(&mut T, I::Item) -> R, R> Iterator for WithState<I, T, F> {
    type Item = R;

    fn next(&mut self) -> Option<R> {
        let item = self.items.next()?;
        Some((self.f)(&mut self.state, item))
    }
}

impl<S: Source, INIT, F, T, R> Source for MapInit<S, INIT, F>
where
    INIT: Fn() -> T + Sync + Send,
    F: Fn(&mut T, S::Item) -> R + Sync + Send,
    R: Send,
{
    type Item = R;
    type Rayon = rayon::iter::MapInit<S::Rayon, INIT, F>;
    type Seq = WithState<S::Seq, T, F>;

    fn rayon(self) -> Self::Rayon {
        self.0.rayon().map_init(self.1, self.2)
    }

    fn seq(self) -> Self::Seq {
        WithState {
            items: self.0.seq(),
            state: (self.1)(),
            f: self.2,
        }
    }
}

impl<S: Source> Par<S> {
    /// `map`.
    pub fn map<F, R>(self, f: F) -> Par<Map<S, F>>
    where
        F: Fn(S::Item) -> R + Sync + Send,
        R: Send,
    {
        Par(Map(self.0, f))
    }

    /// `zip`.
    pub fn zip<Z: IntoParallelIterator>(self, other: Z) -> Par<Zip<S, Z::Source>>
    where
        S::Rayon: IndexedParallelIterator,
        <Z::Source as Source>::Rayon: IndexedParallelIterator,
    {
        Par(Zip(self.0, other.into_par_iter().0))
    }

    /// `enumerate`.
    pub fn enumerate(self) -> Par<Enumerate<S>>
    where
        S::Rayon: IndexedParallelIterator,
    {
        Par(Enumerate(self.0))
    }

    /// `chain`.
    pub fn chain<C>(self, other: C) -> Par<Chain<S, C::Source>>
    where
        C: IntoParallelIterator<Item = S::Item>,
    {
        Par(Chain(self.0, other.into_par_iter().0))
    }

    /// `flat_map_iter`: the items of `f` of each item, in order.
    pub fn flat_map_iter<U, F>(self, f: F) -> Par<FlatMapIter<S, F>>
    where
        F: Fn(S::Item) -> U + Sync + Send,
        U: IntoIterator,
        U::Item: Send,
    {
        Par(FlatMapIter(self.0, f))
    }

    /// `flat_map`: the items of `f` of each item, in order.
    pub fn flat_map<U, F>(self, f: F) -> Par<FlatMap<S, F>>
    where
        F: Fn(S::Item) -> U + Sync + Send,
        U: RayonIntoParallel + IntoIterator<Item = <U as RayonIntoParallel>::Item>,
    {
        Par(FlatMap(self.0, f))
    }

    /// `flatten`.
    pub fn flatten(self) -> Par<Flatten<S>>
    where
        S::Item: RayonIntoParallel + IntoIterator<Item = <S::Item as RayonIntoParallel>::Item>,
    {
        Par(Flatten(self.0))
    }

    /// `with_min_len`.
    pub fn with_min_len(self, min: usize) -> Par<MinLen<S>>
    where
        S::Rayon: IndexedParallelIterator,
    {
        Par(MinLen(self.0, min))
    }

    /// `with_max_len`.
    pub fn with_max_len(self, max: usize) -> Par<MaxLen<S>>
    where
        S::Rayon: IndexedParallelIterator,
    {
        Par(MaxLen(self.0, max))
    }

    /// Rayon's `fold`.
    pub fn fold<T, ID, F>(self, identity: ID, op: F) -> Par<Fold<S, ID, F>>
    where
        ID: Fn() -> T + Sync + Send,
        F: Fn(T, S::Item) -> T + Sync + Send,
        T: Send,
    {
        Par(Fold(self.0, identity, op))
    }

    /// Rayon's `try_fold`.
    pub fn try_fold<T, E, ID, F>(self, identity: ID, op: F) -> Par<TryFold<S, ID, F>>
    where
        ID: Fn() -> T + Sync + Send,
        F: Fn(T, S::Item) -> Result<T, E> + Sync + Send,
        T: Send,
        E: Send,
    {
        Par(TryFold(self.0, identity, op))
    }

    /// `map_init`.
    pub fn map_init<T, R, INIT, F>(self, init: INIT, f: F) -> Par<MapInit<S, INIT, F>>
    where
        INIT: Fn() -> T + Sync + Send,
        F: Fn(&mut T, S::Item) -> R + Sync + Send,
        R: Send,
    {
        Par(MapInit(self.0, init, f))
    }

    /// Rayon's `reduce`: every item combined by `op`, from `identity()`.
    pub fn reduce<ID, F>(self, identity: ID, op: F) -> S::Item
    where
        ID: Fn() -> S::Item + Sync + Send,
        F: Fn(S::Item, S::Item) -> S::Item + Sync + Send,
    {
        if on_caller() {
            self.0.seq().fold(identity(), op)
        } else {
            self.0.rayon().reduce(identity, op)
        }
    }

    /// Rayon's `try_reduce`: the items' values combined by `op`, from `identity()`, or an error.
    pub fn try_reduce<T, E, ID, F>(self, identity: ID, op: F) -> Result<T, E>
    where
        S: Source<Item = Result<T, E>>,
        ID: Fn() -> T + Sync + Send,
        F: Fn(T, T) -> Result<T, E> + Sync + Send,
        T: Send,
        E: Send,
    {
        if on_caller() {
            let mut acc = identity();
            for item in self.0.seq() {
                acc = op(acc, item?)?;
            }
            Ok(acc)
        } else {
            self.0.rayon().try_reduce(identity, op)
        }
    }

    /// `for_each`.
    pub fn for_each<F>(self, f: F)
    where
        F: Fn(S::Item) + Sync + Send,
    {
        if on_caller() {
            self.0.seq().for_each(f);
        } else {
            self.0.rayon().for_each(f);
        }
    }

    /// `for_each_init`: on the calling thread, one state from `init()` for every item.
    pub fn for_each_init<T, INIT, F>(self, init: INIT, f: F)
    where
        INIT: Fn() -> T + Sync + Send,
        F: Fn(&mut T, S::Item) + Sync + Send,
    {
        if on_caller() {
            let mut state = init();
            for item in self.0.seq() {
                f(&mut state, item);
            }
        } else {
            self.0.rayon().for_each_init(init, f);
        }
    }

    /// `try_for_each`: stops at an error.
    pub fn try_for_each<E, F>(self, f: F) -> Result<(), E>
    where
        F: Fn(S::Item) -> Result<(), E> + Sync + Send,
        E: Send,
    {
        if on_caller() {
            let mut iter = self.0.seq();
            iter.try_for_each(f)
        } else {
            self.0.rayon().try_for_each(f)
        }
    }

    /// `try_for_each_init`: on the calling thread, one state from `init()`, stops at the first
    /// error.
    pub fn try_for_each_init<T, E, INIT, F>(self, init: INIT, f: F) -> Result<(), E>
    where
        INIT: Fn() -> T + Sync + Send,
        F: Fn(&mut T, S::Item) -> Result<(), E> + Sync + Send,
        E: Send,
    {
        if on_caller() {
            let mut state = init();
            for item in self.0.seq() {
                f(&mut state, item)?;
            }
            Ok(())
        } else {
            self.0.rayon().try_for_each_init(init, f)
        }
    }

    /// `collect`, in order.
    pub fn collect<C>(self) -> C
    where
        C: FromParallelIterator<S::Item> + FromIterator<S::Item>,
    {
        if on_caller() {
            self.0.seq().collect()
        } else {
            self.0.rayon().collect()
        }
    }

    /// `sum`.
    pub fn sum<T>(self) -> T
    where
        T: Send + core::iter::Sum<S::Item> + core::iter::Sum<T>,
    {
        if on_caller() {
            self.0.seq().sum()
        } else {
            self.0.rayon().sum()
        }
    }

    /// `count`.
    pub fn count(self) -> usize {
        if on_caller() {
            self.0.seq().count()
        } else {
            self.0.rayon().count()
        }
    }

    /// `all`.
    pub fn all<F>(self, f: F) -> bool
    where
        F: Fn(S::Item) -> bool + Sync + Send,
    {
        if on_caller() {
            let mut iter = self.0.seq();
            iter.all(f)
        } else {
            self.0.rayon().all(f)
        }
    }

    /// `any`.
    pub fn any<F>(self, f: F) -> bool
    where
        F: Fn(S::Item) -> bool + Sync + Send,
    {
        if on_caller() {
            let mut iter = self.0.seq();
            iter.any(f)
        } else {
            self.0.rayon().any(f)
        }
    }

    /// `max`.
    pub fn max(self) -> Option<S::Item>
    where
        S::Item: Ord,
    {
        if on_caller() {
            self.0.seq().max()
        } else {
            self.0.rayon().max()
        }
    }

    /// `min`.
    pub fn min(self) -> Option<S::Item>
    where
        S::Item: Ord,
    {
        if on_caller() {
            self.0.seq().min()
        } else {
            self.0.rayon().min()
        }
    }
}

/// `into_par_iter`: a loop over the items.
pub trait IntoParallelIterator {
    /// The items.
    type Item: Send;
    /// The loop.
    type Source: Source<Item = Self::Item>;

    /// The loop over the items.
    fn into_par_iter(self) -> Par<Self::Source>;
}

impl<T> IntoParallelIterator for T
where
    T: RayonIntoParallel + IntoIterator<Item = <T as RayonIntoParallel>::Item>,
{
    type Item = <T as RayonIntoParallel>::Item;
    type Source = Items<T>;

    fn into_par_iter(self) -> Par<Items<T>> {
        Par(Items(self))
    }
}

impl<S: Source> IntoParallelIterator for Par<S> {
    type Item = S::Item;
    type Source = S;

    fn into_par_iter(self) -> Par<S> {
        self
    }
}

/// `par_iter`: a loop over the items by reference.
pub trait IntoParallelRefIterator<'a> {
    /// The loop.
    type Source: Source;

    /// The loop over the items by reference.
    fn par_iter(&'a self) -> Par<Self::Source>;
}

impl<'a, T: 'a + ?Sized> IntoParallelRefIterator<'a> for T
where
    &'a T: RayonIntoParallel + IntoIterator<Item = <&'a T as RayonIntoParallel>::Item>,
{
    type Source = Items<&'a T>;

    fn par_iter(&'a self) -> Par<Items<&'a T>> {
        Par(Items(self))
    }
}

/// `par_iter_mut`: a loop over the items by mutable reference.
pub trait IntoParallelRefMutIterator<'a> {
    /// The loop.
    type Source: Source;

    /// The loop over the items by mutable reference.
    fn par_iter_mut(&'a mut self) -> Par<Self::Source>;
}

impl<'a, T: 'a + ?Sized> IntoParallelRefMutIterator<'a> for T
where
    &'a mut T: RayonIntoParallel + IntoIterator<Item = <&'a mut T as RayonIntoParallel>::Item>,
{
    type Source = Items<&'a mut T>;

    fn par_iter_mut(&'a mut self) -> Par<Items<&'a mut T>> {
        Par(Items(self))
    }
}

/// `par_chunks` and `par_chunks_exact` of a slice.
pub trait ParallelSlice<T: Sync> {
    /// `par_chunks`.
    fn par_chunks(&self, size: usize) -> Par<Chunks<'_, T>>;
    /// `par_chunks_exact`.
    fn par_chunks_exact(&self, size: usize) -> Par<ChunksExact<'_, T>>;
}

impl<T: Sync> ParallelSlice<T> for [T] {
    fn par_chunks(&self, size: usize) -> Par<Chunks<'_, T>> {
        Par(Chunks(self, size))
    }

    fn par_chunks_exact(&self, size: usize) -> Par<ChunksExact<'_, T>> {
        Par(ChunksExact(self, size))
    }
}

/// `par_chunks_mut` and `par_chunks_exact_mut` of a slice.
pub trait ParallelSliceMut<T: Send> {
    /// `par_chunks_mut`.
    fn par_chunks_mut(&mut self, size: usize) -> Par<ChunksMut<'_, T>>;
    /// `par_chunks_exact_mut`.
    fn par_chunks_exact_mut(&mut self, size: usize) -> Par<ChunksExactMut<'_, T>>;
}

impl<T: Send> ParallelSliceMut<T> for [T] {
    fn par_chunks_mut(&mut self, size: usize) -> Par<ChunksMut<'_, T>> {
        Par(ChunksMut(self, size))
    }

    fn par_chunks_exact_mut(&mut self, size: usize) -> Par<ChunksExactMut<'_, T>> {
        Par(ChunksExactMut(self, size))
    }
}
