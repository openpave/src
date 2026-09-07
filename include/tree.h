/**************************************************************************

	TREE.H - Binary search tree classes

	The contents of this file are subject to the Academic Development
	and Distribution License Version 1.0 (the "License"); you may not
	use this file except in compliance with the License.  You should
	have received a copy of the License with this file.  If you did not
	then please contact whoever distributed this file too you, since
	they may be in violation of the License, and this may affect your
	rights under the License.

	Software distributed under the License is distributed on an "AS IS"
	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
	the License for the specific language governing rights and
	limitations under the License.

	The Initial Developer of the Original Software is Jeremy Lea.

	Portions Copyright (C) 2006-2022 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	Purpose:
		This header implements a templated C++ binary search tree over a
		fixed index array, with AVL and left-leaning red-black balancing.

	History:
		2008/03/27 - Created a basic implementation.

**************************************************************************/

#pragma once
#ifndef __TREE_H
#define __TREE_H

#if !defined(DFLT_BLK)
#define DFLT_BLK    64
#endif

#include "mathplus.h"
#include "meta.h"
#include <cstring>
#include <stdexcept>
#ifdef TEST_TREES
#include <cstdio>
#endif

namespace OP {

/*
 * class tree - Tree base class
 *
 * This class provides the basic working for the rest of the tree classes,
 * including the calculation of the buffer size.
 *
 * This uses index values rather than pointers, and a fixed storage array
 * underneath, to minimize the use of small chunks of memory.  The key class
 * K must be three way comparable, or implement compare().
 *
 * The derived class N provides the balancing, via a node_base with the
 * data it needs, and the descend(), fix() and rebalance() hooks.
 */
template<typename K, typename V, template<typename, typename> class N>
class tree
{
public:
	// A tree is just a pointer and some counters, so can be memmoved.
	using relocatable = std::true_type;
	// The length. Nice for lots of things...
	unsigned length() const noexcept {
		return size;
	}
	// Check if an index is within the set...
	bool inbounds(unsigned p) const noexcept {
		return (p < size ? true : false);
	}
	// Do a key lookup, and return false if the key is not found.
	bool haskey(const K & k) const noexcept {
		return (getposition(k) != UINT_MAX);
	}
	// Allow acces to the keys.
	const K & getkey(unsigned p) const {
		if (!inbounds(p))
			throw std::out_of_range("key index out of bounds!");
		return value[p];
	}
	// We can use node numbers to find our nodes...
	V & operator [] (unsigned p) const {
		return getatposition(p);
	}
	V & getatposition(unsigned p) const {
		if (!inbounds(p))
			throw std::out_of_range("unordered index out of bounds!");
		return value[p];
	}
	V & getatposition_noexcept(unsigned p) const noexcept {
		assert(inbounds(p));
		return value[p];
	}
	// Do a key lookup, and return UINT_MAX if the key is not found.
	unsigned getposition(const K & k) const noexcept {
		unsigned x = root;
		while (x != UINT_MAX) {
			const auto cmp = value[x].compare(k);
			if (cmp == 0)
				break;
			else if (cmp < 0)
				x = value[x].left;
			else
				x = value[x].right;
		}
		return x;
	}
	V & get(const K & k) const {
		return getatposition(getposition(k));
	}
	V & get_noexcept(const K & k) const noexcept {
		return getatposition_noexcept(getposition(k));
	}
	// Allow sorted access by returning the in-order position in the tree.
	V & getatorder(unsigned i) const {
		unsigned x = root, o = 0;
		while (x != UINT_MAX) {
			if (i == o + order(x))
				break;
			else if (i < o + order(x))
				x = value[x].left;
			else {
				o += order(x) + 1;
				x = value[x].right;
			}
		}
		if (x == UINT_MAX)
			throw std::out_of_range("ordered index out of bounds!");
		return value[x];
	}
	// Get the ordered position of an element in the sort.
	unsigned getorderof(const K & k) const noexcept {
		unsigned x = root, o = 0;
		while (x != UINT_MAX) {
			const auto cmp = value[x].compare(k);
			if (cmp == 0) {
				o += order(x);
				break;
			} else if (cmp < 0) {
				x = value[x].left;
			} else {
				o += order(x) + 1;
				x = value[x].right;
			}
		}
		if (x == UINT_MAX)
			o = UINT_MAX;
		return o;
	}
	void empty() {
		allocate(0);
	}

protected:
	unsigned size{0};          // The size of the tree...
	unsigned buffer{0};        // The allocated buffer size...
	unsigned root{UINT_MAX};   // Root of the tree.
	struct _node_base : N<K,V>::node_base {
		_node_base() noexcept
		  : N<K,V>::node_base(), left(UINT_MAX), right(UINT_MAX) {
		}
		unsigned weight = 1;   // Number of nodes below (including this)
		unsigned left, right;  // Left and right node numbers
	};
	template<typename KK, typename VV, typename = void>
	struct _node_val {
		V _v;
		explicit _node_val(const V & v) noexcept
		  : _v(v) {
		}
		explicit _node_val(V && v) noexcept
		  : _v(std::move(v)) {
		}
		operator const V & () const noexcept {
			return _v;
		}
		operator V & () noexcept {
			return _v;
		}
	};
	template<typename KK, typename VV>
	struct _node_val<KK,VV,typename std::enable_if<merged_v<KK,VV>::value
			&& !std::is_same<KK,VV>::value>::type> {
		V _v;
		explicit _node_val(const V & v) noexcept
		  : _v(v) {
		}
		explicit _node_val(V && v) noexcept
		  : _v(std::move(v)) {
		}
		operator const K & () const noexcept {
			return _v;
		}
		operator const V & () const noexcept {
			return _v;
		}
		operator V & () noexcept {
			return _v;
		}
	};
	template<typename KK, typename VV>
	struct _node_val<KK,VV,typename std::enable_if<
			!merged_v<KK,VV>::value>::type> {
		K _k;
		V _v;
		explicit _node_val(const K & k, const V & v)
		  : _k(k), _v(v) {
		}
		explicit _node_val(K && k, V && v) noexcept
		  : _k(std::move(k)), _v(std::move(v)) {
		}
		operator const K & () const noexcept {
			return _k;
		}
		operator const V & () const noexcept {
			return _v;
		}
		operator V & () noexcept {
			return _v;
		}
	};
	struct _V : _node_base, _node_val<K,V> {
		// We can be moved with memmove() if our contents can.
		using relocatable = std::conjunction<is_relocatable<K>,
				is_relocatable<V>>;
		template<typename KK = K, typename VV = V>
		_V(const V & v, typename std::enable_if<
				merged_v<KK,VV>::value>::type * = nullptr) noexcept
		  : _node_base(), _node_val<K,V>(v) {
		}
		template<typename KK = K, typename VV = V>
		_V(const K & k, const V & v, typename std::enable_if<
				!merged_v<KK,VV>::value>::type * = nullptr)
		  : _node_base(), _node_val<K,V>(k,v) {
		}
		template<typename KK = K, typename VV = V>
		_V(V && v, typename std::enable_if<
				merged_v<KK,VV>::value>::type * = nullptr)
		  : _node_base(), _node_val<K,V>(std::move(v)) {
		}
		template<typename KK = K, typename VV = V>
		_V(K && k, V && v, typename std::enable_if<
				!merged_v<KK,VV>::value>::type * = nullptr)
		  : _node_base(), _node_val<K,V>(std::move(k),std::move(v)) {
		}
		_V(const _V & v) noexcept
		  : _node_base(), _node_val<K,V>(v) {
		}
		// Moving keeps the links, since we are being relocated.
		_V(_V && v) noexcept
		  : _node_base(std::move(v)), _node_val<K,V>(std::move(v)) {
		}
		// Placement new to support in-place initialization in the list.
		void * operator new (size_t, void * p) noexcept {
			return p;
		}
		void operator delete (void *, void *) noexcept {
		}
		// Compare a key with this node.  Less means the key is to the left.
		auto compare(const K & k) const noexcept {
			return OP::compare(k,static_cast<const K &>(*this));
		}
	} * value{nullptr};       // Take a guess...

	// Simple constructor...
	explicit tree(unsigned b = DFLT_BLK) noexcept
	  : block(b > 1 ? b : 1) {
	}
	// Copy constructor.
	tree(const tree & t)
	  : block(t.block) {
		allocate(t.size);
		// The other real tree is responsible for the copy.
	}
	// Move constructor.
	tree(tree && t) noexcept
	  : size(t.size), buffer(t.buffer), root(t.root), value(t.value),
		block(t.block) {
		t.size = 0;
		t.buffer = 0;
		t.root = UINT_MAX;
		t.value = nullptr;
	}
	// Prevent copy assignments (they're probably wrong...)
	tree & operator = (const tree &) = delete;
	tree & operator = (tree && t) noexcept {
		std::swap(size,t.size);
		std::swap(buffer,t.buffer);
		std::swap(root,t.root);
		std::swap(value,t.value);
		std::swap(block,t.block);
		return *this;
	}
	~tree() {
		deallocate();
	}
	// Make some space...
	void allocate(unsigned s) {
		const unsigned b = bufsize(s);
		if (b == buffer)
			return;
		if (b == 0) {
			deallocate();
			return;
		}
		_V * temp = static_cast<_V *>(realloc(value,b*sizeof(_V)));
		if (temp == nullptr)
			throw std::bad_alloc();
		value = temp;
		buffer = b;
	}
	// Insert an element
	unsigned insert(const _V & v) noexcept {
		new(&value[size]) _V(v);
		return size++;
	}
	unsigned insert(_V && v) noexcept {
		new(&value[size]) _V(std::move(v));
		return size++;
	}
	void expunge(unsigned p) noexcept {
		// Do the ugly work of removing the element and adjusting the
		// offsets into value[].  This would be better if deferred to a
		// compact() function of some form and used the nodes to make a
		// free list.
		value[p].~_V();
		if (--size > p)
			relocate(&value[p],&value[p+1],size-p);
		if (root != UINT_MAX && root > p)
			root--;
		for (unsigned i = 0; i < size; i++) {
			if (value[i].left != UINT_MAX && value[i].left > p)
				value[i].left--;
			if (value[i].right != UINT_MAX && value[i].right > p)
				value[i].right--;
		}
	}
	// This is the number of nodes in this sub-tree including the root
	unsigned weight(unsigned r) const noexcept {
		return (r != UINT_MAX ? value[r].weight : 0);
	}
	// This is the number of nodes in the left sub-tree
	unsigned order(unsigned r) const noexcept {
		return (r != UINT_MAX ? weight(value[r].left) : 0);
	}
	// Get the new weight if we have disturbed the tree
	unsigned new_weight(unsigned r) const noexcept {
		return weight(value[r].left)+weight(value[r].right)+1;
	}
	// Rotate the sub-tree rooted at r left or right.  These maintain the
	// weights, and then let the derived class fix up its own data.
	void rotate_left(unsigned & r) noexcept {
		unsigned x = value[r].right;
		value[r].right = value[x].left;
		value[r].weight -= weight(x)-weight(value[x].left);
		self().fix(r);
		value[x].weight += weight(r)-weight(value[x].left);
		value[x].left = r;
		self().fix(x);
		r = x;
	}
	void rotate_right(unsigned & r) noexcept {
		unsigned x = value[r].left;
		value[r].left = value[x].right;
		value[r].weight -= weight(x)-weight(value[x].right);
		self().fix(r);
		value[x].weight += weight(r)-weight(value[x].right);
		value[x].right = r;
		self().fix(x);
		r = x;
	}
	// Append a node to the sub-tree rooted at r.  The position in value[]
	// is returned in p.  The derived class rebalances on the way back up.
	void append(unsigned & r, _V && v, unsigned * p) {
		// If we're UINT_MAX that means we need to make a new node...
		if (r == UINT_MAX) {
			*p = r = insert(std::move(v));
		} else {
			const auto cmp = value[r].compare(v);
			if (cmp == 0) {
				// Key already exists, so replace.
				value[*p = r]._v = std::move(v._v);
				return;
			} else if (cmp < 0)
				append(value[r].left,std::move(v),p);
			else
				append(value[r].right,std::move(v),p);
			if (*p != UINT_MAX) {
				value[r].weight = new_weight(r);
				self().fix(r);
			}
		}
		self().rebalance(r);
	}
	// Remove the node with key k from the sub-tree rooted at r.  The old
	// position in value[] is returned in p (UINT_MAX if not found), and
	// must be expunged by the caller.
	void remove(unsigned & r, const K & k, unsigned * p) {
		if (r == UINT_MAX)
			return;
		auto cmp = value[r].compare(k);
		// Let the derived class fix things up on the way down.  This can
		// re-root the sub-tree, so we need to compare again if it does.
		const unsigned o = r;
		self().descend(r,cmp < 0);
		if (r != o)
			cmp = value[r].compare(k);
		if (cmp == 0) {
			// We've found our node, and it has no right sub-tree.
			if (value[r].right == UINT_MAX) {
				*p = r, r = value[r].left, value[*p].left = UINT_MAX;
				return;
			}
			// We've found our node, but it's not a leaf. Swap it with
			// the minimum right node and then remove that node...
			unsigned x = value[r].right;
			while (value[x].left != UINT_MAX)
				x = value[x].left;
			std::swap(value[r]._v,value[x]._v);
			remove(value[r].right,k,p);
		} else if (cmp < 0)
			remove(value[r].left,k,p);
		else
			remove(value[r].right,k,p);
		if (*p != UINT_MAX) {
			value[r].weight = new_weight(r);
			self().fix(r);
		}
		self().rebalance(r);
	}

public:
	// Add a node, replacing the value if the key already exists.
	template<typename KK = K, typename VV = V,
		typename = typename std::enable_if<merged_v<KK,VV>::value>::type>
	void add(const V & v) {
		add_node(_V(v));
	}
	template<typename KK = K, typename VV = V,
		typename = typename std::enable_if<!merged_v<KK,VV>::value>::type>
	void add(const K & k, const V & v) {
		add_node(_V(k,v));
	}
	template<typename KK = K, typename VV = V,
		typename = typename std::enable_if<merged_v<KK,VV>::value>::type>
	void add(V && v) {
		add_node(_V(std::move(v)));
	}
	template<typename KK = K, typename VV = V,
		typename = typename std::enable_if<!merged_v<KK,VV>::value>::type>
	void add(K && k, V && v) {
		add_node(_V(std::move(k),std::move(v)));
	}
	// Remove a node.  Does nothing if the key is not in the tree.
	void remove(const K & k) {
		unsigned p = UINT_MAX;
		// We swap values around on the way down, so if the key is one of
		// ours we need to work from a copy.
		if (static_cast<const void *>(&k) >= static_cast<const void *>(value)
		 && static_cast<const void *>(&k) < static_cast<const void *>(value+buffer)) {
			const K c(k);
			return remove(c);
		}
		// The derived class may assume the key exists on the way down.
		if (!haskey(k))
			return;
		remove(root,k,&p);
		if (p == UINT_MAX)
			return;
		expunge(p);
		allocate(size);
#ifdef TEST_TREES
		self().check();
#endif
	}

protected:
	void add_node(_V && v) {
		unsigned p = UINT_MAX;
		allocate(size+1);
		append(root,std::move(v),&p);
		allocate(size);
#ifdef TEST_TREES
		self().check();
#endif
	}

private:
	unsigned block;            // The minimum block size.
	// The derived class provides node_base, descend(), fix() and
	// rebalance(), and check() when testing.
	N<K,V> & self() noexcept {
		return static_cast<N<K,V> &>(*this);
	}
	// Calculate the buffer size.
	unsigned bufsize(unsigned s) noexcept {
		while (s > 8*block)
			block *= 8;
		//while (64*s < block)
		//	block /= 8;
		return block*(s/block+((s%block)?1:0));
	}
	// cleanup
	void deallocate() noexcept {
		for (unsigned i = 0; i < size; i++)
			value[i].~_V();
		free(value);
		value = nullptr;
		buffer = 0;
		size = 0;
		root = UINT_MAX;
	}
};

/*
 * class ktree_avl
 *
 * A key/value tree, like ksset<K,V>, using the AVL implementation since
 * it is relatively simple.
 *
 * See https://en.wikipedia.org/wiki/AVL_tree
 */
template<typename K, typename V = K>
class ktree_avl :
	public tree<K,V,ktree_avl>
{
protected:
	using _V = typename tree<K,V,OP::ktree_avl>::_V;
	using tree<K,V,OP::ktree_avl>::value;
	using tree<K,V,OP::ktree_avl>::root;
	using tree<K,V,OP::ktree_avl>::size;
	using tree<K,V,OP::ktree_avl>::allocate;
	using tree<K,V,OP::ktree_avl>::append;
	using tree<K,V,OP::ktree_avl>::weight;
	using tree<K,V,OP::ktree_avl>::rotate_left;
	using tree<K,V,OP::ktree_avl>::rotate_right;

public:
	// Make one...
	explicit ktree_avl(unsigned b = DFLT_BLK) noexcept
	  : tree<K,V,OP::ktree_avl>(b) {
	}
	// Copy constructor.
	ktree_avl(const ktree_avl & t)
	  : tree<K,V,OP::ktree_avl>(t) {
		unsigned p = UINT_MAX;
		for (unsigned i = 0; i < t.size; i++)
			append(root,_V(t.value[i]),&p);
	}
	// Move constructor.
	ktree_avl(ktree_avl && t) noexcept
	  : tree<K,V,OP::ktree_avl>(std::move(t)) {
	}
	ktree_avl & operator = (const ktree_avl & t) {
		if (this == &t)
			return *this;
		allocate(0);
		allocate(t.size);
		unsigned p = UINT_MAX;
		for (unsigned i = 0; i < t.size; i++)
			append(root,_V(t.value[i]),&p);
		return *this;
	}
	ktree_avl & operator = (ktree_avl && t) noexcept {
		tree<K,V,OP::ktree_avl>::operator=(std::move(t));
		return *this;
	}
	// Clean up
	~ktree_avl() {
	}
#ifdef TEST_TREES
	void check() {
		int h;
		unsigned s = 0;
		assert_avl(root,&h,&s);
		if (s != size)
			throw std::runtime_error("oops");
	}
	void print() {
		if (root == UINT_MAX)
			printf("Empty!\n");
		else
			print(0,root);
	}
#endif

private:
	friend class tree<K,V,OP::ktree_avl>;

	// For AVL trees the only additional node information is the height
	struct node_base {
		int height = 1;
	};

	int height(unsigned r) const noexcept {
		return (r != UINT_MAX ? value[r].height : 0);
	}
	int balance(unsigned r) const noexcept {
		return height(value[r].right)-height(value[r].left);
	}
	int new_height(unsigned r) const noexcept {
		return std::max(height(value[r].left),height(value[r].right))+1;
	}
	// Nothing to do on the way down.
	void descend(unsigned &, bool) noexcept {
	}
	// Called by the tree when the children of r have changed.
	void fix(unsigned r) noexcept {
		value[r].height = new_height(r);
	}
	// Called by the tree on the way back up from an append or remove.
	void rebalance(unsigned & r) noexcept {
		if (r == UINT_MAX || value[r].height < 2)
			return;
		const int b = balance(r);
		if (b < -1) {
			if (balance(value[r].left) > 0)
				rotate_left(value[r].left);
			rotate_right(r);
		} else if (b > 1) {
			if (balance(value[r].right) < 0)
				rotate_right(value[r].right);
			rotate_left(r);
		}
	}
#ifdef TEST_TREES
	void assert_avl(unsigned r, int * h, unsigned * s) {
		int lh, rh;
		unsigned ls = 0, rs = 0;
		if (r == UINT_MAX) {
			*h = 0;
			return;
		}
		assert_avl(value[r].left,&lh,&ls);
		assert_avl(value[r].right,&rh,&rs);
		*h = std::max(lh,rh)+1;
		*s += ls+rs+1;
		if (value[r].height != new_height(r))
			throw std::runtime_error("oops");
		if (value[r].height != *h)
			throw std::runtime_error("oops");
		if (abs(balance(r)) > 1)
			throw std::runtime_error("oops");
		if (balance(r) != (rh-lh))
			throw std::runtime_error("oops");
		if (weight(r) != (ls+rs+1))
			throw std::runtime_error("oops");
	}
	void print(int level, unsigned r) {
		if (value[r].right != UINT_MAX)
			print(level+1,value[r].right);
		printf("%2d (%2i %2i %+i): ",r,weight(r),height(r),balance(r));
		for (int i = 0; i < level; i++)
			printf(" ");
		printf("%2d: %2.1f %s\n",value[r]._v.i,value[r]._v.d,
			(value[r].height != new_height(r) ? "***" : ""));
		if (value[r].left != UINT_MAX)
			print(level+1,value[r].left);
	}
#endif
};

/*
 * class ktree_llrb
 *
 * A key/value tree, like ksset<K,V>, using a left-leaning red-black
 * tree.  This is the Sedgewick 2-3 tree variant, where all of the fix
 * ups for an append are done on the way back up, and only a remove has
 * to push a red link down ahead of itself.
 *
 * https://sedgewick.io/wp-content/themes/sedgewick/papers/2008LLRB.pdf
 */
template<typename K, typename V = K>
class ktree_llrb :
	public tree<K,V,ktree_llrb>
{
protected:
	using _V = typename tree<K,V,OP::ktree_llrb>::_V;
	using tree<K,V,OP::ktree_llrb>::value;
	using tree<K,V,OP::ktree_llrb>::root;
	using tree<K,V,OP::ktree_llrb>::size;
	using tree<K,V,OP::ktree_llrb>::allocate;
	using tree<K,V,OP::ktree_llrb>::append;
	using tree<K,V,OP::ktree_llrb>::weight;
	using tree<K,V,OP::ktree_llrb>::rotate_left;
	using tree<K,V,OP::ktree_llrb>::rotate_right;

public:
	// Make one...
	explicit ktree_llrb(unsigned b = DFLT_BLK) noexcept
	  : tree<K,V,OP::ktree_llrb>(b) {
	}
	// Copy constructor.
	ktree_llrb(const ktree_llrb & t)
	  : tree<K,V,OP::ktree_llrb>(t) {
		unsigned p = UINT_MAX;
		for (unsigned i = 0; i < t.size; i++)
			append(root,_V(t.value[i]),&p);
	}
	// Move constructor.
	ktree_llrb(ktree_llrb && t) noexcept
	  : tree<K,V,OP::ktree_llrb>(std::move(t)) {
	}
	ktree_llrb & operator = (const ktree_llrb & t) {
		if (this == &t)
			return *this;
		allocate(0);
		allocate(t.size);
		unsigned p = UINT_MAX;
		for (unsigned i = 0; i < t.size; i++)
			append(root,_V(t.value[i]),&p);
		return *this;
	}
	ktree_llrb & operator = (ktree_llrb && t) noexcept {
		tree<K,V,OP::ktree_llrb>::operator=(std::move(t));
		return *this;
	}
	// Clean up
	~ktree_llrb() {
	}
#ifdef TEST_TREES
	void check() {
		unsigned s = 0;
		if (isred(root))
			throw std::runtime_error("oops");
		assert_llrb(root,&s);
		if (s != size)
			throw std::runtime_error("oops");
	}
	void print() {
		if (root == UINT_MAX)
			printf("Empty!\n");
		else
			print(0,root);
	}
#endif

private:
	friend class tree<K,V,OP::ktree_llrb>;

	// For LLRB trees the only additional node information is the colour
	// of the link from the parent.  New nodes are always red.
	struct node_base {
		bool red = true;
	};

	bool isred(unsigned r) const noexcept {
		return (r != UINT_MAX && value[r].red);
	}
	unsigned left(unsigned r) const noexcept {
		return (r != UINT_MAX ? value[r].left : UINT_MAX);
	}
	// Flip the colours of a node and its children.
	void flip(unsigned r) noexcept {
		value[r].red = !value[r].red;
		if (value[r].left != UINT_MAX)
			value[value[r].left].red = !value[value[r].left].red;
		if (value[r].right != UINT_MAX)
			value[value[r].right].red = !value[value[r].right].red;
	}
	// Rotations, which also have to move the colours around.
	void lean_left(unsigned & r) noexcept {
		const bool c = value[r].red;
		rotate_left(r);
		value[r].red = c;
		value[value[r].left].red = true;
	}
	void lean_right(unsigned & r) noexcept {
		const bool c = value[r].red;
		rotate_right(r);
		value[r].red = c;
		value[value[r].right].red = true;
	}
	// Push a red link down towards the node being removed, so that we
	// never have to remove a black leaf.  This assumes the key exists.
	void descend(unsigned & r, bool goleft) noexcept {
		if (&r == &root && !isred(value[r].left) && !isred(value[r].right))
			value[r].red = true;
		if (goleft) {
			if (!isred(value[r].left) && !isred(left(value[r].left))) {
				flip(r);
				if (isred(left(value[r].right))) {
					lean_right(value[r].right);
					lean_left(r);
					flip(r);
				}
			}
		} else {
			if (isred(value[r].left))
				lean_right(r);
			if (value[r].right == UINT_MAX)
				return;
			if (!isred(value[r].right) && !isred(left(value[r].right))) {
				flip(r);
				if (isred(left(value[r].left))) {
					lean_right(r);
					flip(r);
				}
			}
		}
	}
	// Nothing to fix; the rotations look after the colours.
	void fix(unsigned) noexcept {
	}
	// Restore the left-leaning invariants on the way back up.
	void rebalance(unsigned & r) noexcept {
		if (r == UINT_MAX)
			return;
		if (isred(value[r].right) && !isred(value[r].left))
			lean_left(r);
		if (isred(value[r].left) && isred(left(value[r].left)))
			lean_right(r);
		if (isred(value[r].left) && isred(value[r].right))
			flip(r);
		if (&r == &root)
			value[r].red = false;
	}
#ifdef TEST_TREES
	// Returns the black height, and checks the invariants on the way.
	int assert_llrb(unsigned r, unsigned * s) {
		unsigned ls = 0, rs = 0;
		if (r == UINT_MAX)
			return 0;
		if (isred(value[r].right))
			throw std::runtime_error("oops");
		if (isred(r) && isred(value[r].left))
			throw std::runtime_error("oops");
		const int lh = assert_llrb(value[r].left,&ls);
		const int rh = assert_llrb(value[r].right,&rs);
		if (lh != rh)
			throw std::runtime_error("oops");
		if (weight(r) != (ls+rs+1))
			throw std::runtime_error("oops");
		*s += ls+rs+1;
		return lh+(isred(r) ? 0 : 1);
	}
	void print(int level, unsigned r) {
		if (value[r].right != UINT_MAX)
			print(level+1,value[r].right);
		printf("%2d (%2i %s): ",r,weight(r),(value[r].red ? "RED  " : "BLACK"));
		for (int i = 0; i < level; i++)
			printf(" ");
		printf("%2d: %2.1f\n",value[r]._v.i,value[r]._v.d);
		if (value[r].left != UINT_MAX)
			print(level+1,value[r].left);
	}
#endif
};

} // namespace OP

#endif // TREE_H
