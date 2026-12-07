/**************************************************************************

	AUTODELETE.H - Simple RAII smart pointers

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

	Portions Copyright (C) 2014-2022 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	Purpose:
		This header implements templated C++ classes for RAII (Resource
		Allocation Is Initialization), without the bulk of the STL's
		implementation.  These are not reference counted or container safe,
		they are only intended to free allocated memory when throwing.

	History:
		2014/02/06 - Created a basic implementation.

**************************************************************************/

#ifndef __AUTODELETE_H
#define __AUTODELETE_H

#include <utility>

namespace OP {

template<typename T>
class autodelete
{
public:
	explicit autodelete(T * p) noexcept
	  : ptr(p) {
	}
	~autodelete() {
		delete [] ptr;
	}
	autodelete(const autodelete &) = delete;
	autodelete(autodelete && a) noexcept
	  : ptr(a.ptr) {
		a.ptr = nullptr;
	}
	autodelete & operator = (const autodelete &) = delete;
	autodelete & operator = (autodelete && a) noexcept {
		std::swap(ptr,a.ptr);
		return *this;
	}
	// These take any type of index, so that they are always a better
	// match than converting to a pointer and indexing that.  With one
	// type of index the two are ambiguous for some of the others (an
	// int, where a pointer is 32 bits).
	template<typename I>
	T & operator [] (I i) noexcept {
		return ptr[i];
	}
	template<typename I>
	const T & operator [] (I i) const noexcept {
		return ptr[i];
	}
	T & operator * () noexcept {
		return *ptr;
	}
	T & operator * () const noexcept {
		return *ptr;
	}
	T * operator -> () noexcept {
		return ptr;
	}
	T * operator -> () const noexcept {
		return ptr;
	}
	operator T * () noexcept {
		return ptr;
	}
	operator void * () noexcept {
		return ptr;
	}

private:
	T * ptr = nullptr;
};

} // namespace OP

#endif // AUTODELETE_H
